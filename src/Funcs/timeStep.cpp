#include "timeStep.h"

namespace {
using Vec = std::vector<double>;

// max |d/v|; denominators are floored at 1e-20 and NaN/Inf are ignored
double maxRate(const Vec &d, const Vec &v) {
    double m = 0.0;
    const double *__restrict pd = d.data(), *__restrict pv = v.data();
    #pragma omp simd reduction(max:m)
    for (int im = 0; im < NMESHP; ++im) {
        double den = std::fabs(pv[im]);
        den = (den <= 1.7e308) ? den : 1e-20;
        den = (den > 1e-20) ? den : 1e-20;
        double val = std::fabs(pd[im] / den);
        val = (val <= 1.7e308) ? val : 0.0;
        m = (val > m) ? val : m;
    }
    return m;
}
// Slope criterion: max |d(slope)/dt * dr / v| * 2/pi. The slopes kept by the code are the finite
// differences rebuilt below (centralSlope/edgeSlope), so their rate of change is the same finite
// difference applied to d. (The solved Hermite slopes are discarded every step; at the edge they jump
// back to the boundary condition each time, which is not a change in time and pinned dt at dtmin.)
double maxSlopeRate(const Vec &d, const Vec &v) {
    double m = 0.0;
    const int e = NMESHP - 1;
    auto add = [&](double slope, double dr, double den) {
        den = std::isfinite(den) ? std::max(std::fabs(den), 1e-20) : 1e-20;
        const double val = std::fabs(slope * dr / den) * (2.0 / pi);
        if (std::isfinite(val) && val > m) m = val;
    };
    add((d[1] - d[0]) / (aR[1] - aR[0]), aR[1] - aR[0], v[0]);
    for (int im = 1; im < e; ++im)
        add((d[im + 1] - d[im - 1]) / (aR[im + 1] - aR[im - 1]), aR[im + 1] - aR[im], v[im]);
    add((d[e] - d[e - 1]) / (aR[e] - aR[e - 1]), aR[e] - aR[e - 1], v[e]);
    return m;
}
void centralSlope(Vec &xv, const Vec &v) {
    for (int im = 1; im < NMESHP - 1; ++im) xv[im] = (v[im + 1] - v[im - 1]) / (aR[im + 1] - aR[im - 1]);
}
void edgeSlope(Vec &xv, const Vec &v) {
    const int e = NMESHP - 1;
    xv[0] = (v[1] - v[0]) / (aR[1] - aR[0]);
    xv[e] = (v[e] - v[e - 1]) / (aR[e] - aR[e - 1]);
}
// Ion density cannot drop below nevac; energy and slopes scale with it
void floorDensity(Vec &n, Vec &E, Vec &xn, Vec &xE) {
    for (int im = 0; im < NMESHP; ++im) {
        if (n[im] < nevac) {
            E[im] = E[im] * nevac / n[im];
            xn[im] = xn[im] * nevac / n[im];
            xE[im] = xE[im] * nevac / n[im];
            n[im] = nevac;
        }
    }
}
void limitTemperature(const Vec &n, Vec &E, Vec &xE, double Tmin, double Tmax) {
    for (int im = 0; im < NMESHP; ++im) {
        if (E[im] / (3.0 / 2.0 * n[im]) < Tmin) {
            xE[im] = xE[im] * (3.0 / 2.0 * n[im]) * Ta0 / E[im];
            E[im] = (3.0 / 2.0 * n[im]) * Tmin;
        }
        if (E[im] / (3.0 / 2.0 * n[im]) > Tmax) {
            xE[im] = xE[im] * (3.0 / 2.0 * n[im]) * Ta0 / E[im];
            E[im] = (3.0 / 2.0 * n[im]) * Tmax;
        }
    }
}
} // namespace


void timeStep() {
    double daccur = accur * 1.1;
    int success = 0;
    int TimeStepCounter = 0;
    double drmaxold = 0;
    double drmax4old = 0;
    bool dtfix = false;

    double w = 0.0;

    int counter = 0;

    //double tfact = (1.0 - 0.99 * exp(-tmain / 1e-4));
    double tfact = 1.0;

    while (success == 0) {
        counter++;
        drmaxold = drmax;
        drmax4old = drmax4;
        // cout << " dtnew " << dtnew << endl ;

        w = dtnew / oldtstep; // REFERENCE work Implementation of an Adaptive BDF2 Formula and Comparison with the MATLAB Ode15s

        if (Nit > 10) {
            coef1 = (1 + w) / (1 + 2 * w);
            coef2 = pow((1 + w), 2) / (1 + 2 * w);
            coef3 = pow(w, 2) / (1 + 2 * w);
        }
        else {
            coef1 = 2.0 / 3.0;
            coef2 = 4.0 / 3.0;
            coef3 = 1.0 / 3.0;
        }

        // #include "../Phys/solve_Ab=x_v3.03.h" // solve a first time with the previous time step
        solverAb_x();

        // Fastest relative change of any density or energy, and of any slope
        drmax = 0.0; // global: drmaxold (top of loop) must see this value next iteration
        drmax4 = 0.0;
        const std::pair<const Vec *, const Vec *> vals[] = {
            {&dnr_cn.dne, &nr.ne}, {&dEr_cn.dEe, &Er.Ee},
            {&dnr_cn.dnH, &nr.nH}, {&dEr_cn.dEH, &Er.EH},
            {&dnr_cn.dnH2, &nr.nH2}, {&dEr_cn.dEH2, &Er.EH2},
            {&dnr_cn.dnHi, &nr.nHi}, {&dEr_cn.dEHi, &Er.EHi},
            {&dnr_cn.dnH2i, &nr.nH2i}, {&dEr_cn.dEH2i, &Er.EH2i},
            {&dnr_cn.dnH3i, &nr.nH3i}, {&dEr_cn.dEH3i, &Er.EH3i},
            {&dnr_cn.dnHeI, &nr.nHeI}, {&dEr_cn.dEHeI, &Er.EHeI},
            {&dnr_cn.dnHeII, &nr.nHeII}, {&dEr_cn.dEHeII, &Er.EHeII},
            {&dnr_cn.dnHeIII, &nr.nHeIII}, {&dEr_cn.dEHeIII, &Er.EHeIII},
        };
        const std::pair<const Vec *, const Vec *> slopes[] = {
            {&dnr_cn.dne, &nr.ne}, {&dEr_cn.dEe, &Er.Ee},
            {&dnr_cn.dnH, &nr.nH}, {&dEr_cn.dEH, &Er.EH},
            {&dnr_cn.dnH2, &nr.nH2}, {&dEr_cn.dEH2, &Er.EH2},
            {&dnr_cn.dnHi, &nr.nHi}, {&dEr_cn.dEHi, &Er.EHi},
            {&dnr_cn.dnH2i, &nr.nH2i}, {&dEr_cn.dEH2i, &Er.EH2i},
            {&dnr_cn.dnH3i, &nr.nH3i}, {&dEr_cn.dEH3i, &Er.EH3i},
            {&dnr_cn.dnHeI, &nr.nHeI}, {&dEr_cn.dEHeI, &Er.EHeI},
            {&dnr_cn.dnHeII, &nr.nHeII}, {&dEr_cn.dEHeII, &Er.EHeII},
            {&dnr_cn.dnHeIII, &nr.nHeIII}, {&dEr_cn.dEHeIII, &Er.EHeIII},
        };
        for (const auto &p : vals) drmax = std::max(drmax, maxRate(*p.first, *p.second));
        for (const auto &p : slopes) drmax4 = std::max(drmax4, maxSlopeRate(*p.first, *p.second));
        if (bimpur) {
            drmax = std::max(drmax, maxRate(dnr_cn.dnCI, nr.nCI));
            drmax4 = std::max(drmax4, maxSlopeRate(dnr_cn.dnCI, nr.nCI));
            drmax = std::max(drmax, maxRate(dnr_cn.dnCII, nr.nCII));
            drmax4 = std::max(drmax4, maxSlopeRate(dnr_cn.dnCII, nr.nCII));
            drmax = std::max(drmax, maxRate(dnr_cn.dnCIII, nr.nCIII));
            drmax4 = std::max(drmax4, maxSlopeRate(dnr_cn.dnCIII, nr.nCIII));
            drmax = std::max(drmax, maxRate(dnr_cn.dnCIV, nr.nCIV));
            drmax4 = std::max(drmax4, maxSlopeRate(dnr_cn.dnCIV, nr.nCIV));
            drmax = std::max(drmax, maxRate(dnr_cn.dnCV, nr.nCV));
            drmax4 = std::max(drmax4, maxSlopeRate(dnr_cn.dnCV, nr.nCV));
        }
        drmax4 = drmax4 / 2.0;
        if (dtnew > dtmin * tfact) {
            daccur = max(abs(drmax), abs(drmax4)) * dtnew;
        }
        else {
            daccur = accur / 1.1;
        }

        if (dtfix) {
            dt = oldtstep;
            daccur = accur / 1.1;
        }
        else {
            dt = accur / max(abs(drmax), abs(drmax4)) * 0.5; // ideal time step for this loop
            if (TimeStepCounter > 5) {
                dt *= 0.5;
            }
        }

        if (dtsmooth && !dtfix) {
            if (max(abs(drmax), abs(drmax4)) >= max(abs(drmaxold), abs(drmax4old)) && TimeStepCounter > 0 && daccur > accur) {
                dtfix = true;
                dt = 0.1 * oldtstep;
                // cout << "DISCONTINUITY!!!" << endl;
                // cout << "dt will be " << dt << endl;
            }
        }

        if (daccur < accur) { // calculation was accurate enough
            success = 1;
            if (oldtstep / dtnew * daccur / olddaccur > shokparam && TimeStepCounter == 0 && dtnew > oldtstep) {
                dt = 0.1 * std::min(dt, dtnew);
                // cout << "!!!!!!!!!!!!!!shock incoming...!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!" << endl;
            }
            if (dt > dtnew) {
                dt = std::min(dt, maxtstepincrement * dtnew);
                // dt = (dt + dtnew) / 2.0;
            }
        }
        else { // calculation was not accurate enough
            success = 0;
            /// cout << " new time step " << endl;
        }

        if (success == 1) {
            nr_m1.nH = nr.nH; // pre-step H temperature, used if nH hits its floor
            Er_m1.EH = Er.EH;

            // Species that are advanced together with their energy (electrons are index 0)
            struct Species {
                double *n, *E, *xn, *xE;
                const double *dn, *dE, *dxn, *dxE;
            };
            const Species sp[] = {
                {nr.ne.data(), Er.Ee.data(), nr.xne.data(), Er.xEe.data(), dnr_cn.dne.data(), dEr_cn.dEe.data(), dnr_cn.dxne.data(), dEr_cn.dxEe.data()},
                {nr.nH.data(), Er.EH.data(), nr.xnH.data(), Er.xEH.data(), dnr_cn.dnH.data(), dEr_cn.dEH.data(), dnr_cn.dxnH.data(), dEr_cn.dxEH.data()},
                {nr.nH2.data(), Er.EH2.data(), nr.xnH2.data(), Er.xEH2.data(), dnr_cn.dnH2.data(), dEr_cn.dEH2.data(), dnr_cn.dxnH2.data(), dEr_cn.dxEH2.data()},
                {nr.nHi.data(), Er.EHi.data(), nr.xnHi.data(), Er.xEHi.data(), dnr_cn.dnHi.data(), dEr_cn.dEHi.data(), dnr_cn.dxnHi.data(), dEr_cn.dxEHi.data()},
                {nr.nH2i.data(), Er.EH2i.data(), nr.xnH2i.data(), Er.xEH2i.data(), dnr_cn.dnH2i.data(), dEr_cn.dEH2i.data(), dnr_cn.dxnH2i.data(), dEr_cn.dxEH2i.data()},
                {nr.nH3i.data(), Er.EH3i.data(), nr.xnH3i.data(), Er.xEH3i.data(), dnr_cn.dnH3i.data(), dEr_cn.dEH3i.data(), dnr_cn.dxnH3i.data(), dEr_cn.dxEH3i.data()},
                {nr.nHeI.data(), Er.EHeI.data(), nr.xnHeI.data(), Er.xEHeI.data(), dnr_cn.dnHeI.data(), dEr_cn.dEHeI.data(), dnr_cn.dxnHeI.data(), dEr_cn.dxEHeI.data()},
                {nr.nHeII.data(), Er.EHeII.data(), nr.xnHeII.data(), Er.xEHeII.data(), dnr_cn.dnHeII.data(), dEr_cn.dEHeII.data(), dnr_cn.dxnHeII.data(), dEr_cn.dxEHeII.data()},
                {nr.nHeIII.data(), Er.EHeIII.data(), nr.xnHeIII.data(), Er.xEHeIII.data(), dnr_cn.dnHeIII.data(), dEr_cn.dEHeIII.data(), dnr_cn.dxnHeIII.data(), dEr_cn.dxEHeIII.data()},
            };
            const int nsp = sizeof(sp) / sizeof(sp[0]);

            // One step size for all species and points (conservative). On a forced step
            // (dtnew <= dtmin or dtfix) a species whose density AND energy would both change
            // by more than accur limits the step globally, instead of being advanced locally
            // by a smaller dt while tmain advances by dtnew.
            double dtstep = dtnew;
            for (int k = 0; k < nsp; ++k) {
                for (int im = 0; im < NMESHP; ++im) {
                    const double chn = std::fabs(sp[k].dn[im]) * dtnew;
                    const double chE = std::fabs(sp[k].dE[im]) * dtnew;
                    const double vn = std::fabs(sp[k].n[im]);
                    const double vE = std::fabs(sp[k].E[im]);
                    // A density already at the floor (nevac) that still decreases is clamped below, so its
                    // relative change never gets smaller and must not limit the step
                    const bool atFloor = sp[k].n[im] <= nevac * (1.0 + 1e-9) && sp[k].dn[im] < 0.0;
                    if (!atFloor && vn > 0.0 && vE > 0.0 && chn > accur * vn && chE > accur * vE) {
                        const double d = dtnew * std::min(accur * vn / chn, accur * vE / chE);
                        if (std::isfinite(d)) dtstep = std::min(dtstep, d);
                    }
                }
            }
            // Safety net against stalling: never go below 1e-3*dtmin (still the same step everywhere)
            const double dtstepmin = 1.0e-3 * dtmin * tfact;
            if (dtstep < dtnew) {
                if (dtstep < dtstepmin) dtstep = std::min(dtstepmin, dtnew);
                cout << "\033[1;33m[timeStep] forced step reduced globally: dt = " << scientific << setprecision(3)
                     << dtstep << " (dtnew = " << dtnew << ") at t = " << tmain << "\033[0m" << endl;
            }

            // Heavy species
            for (int k = 1; k < nsp; ++k) {
                for (int im = 0; im < NMESHP; ++im) {
                    sp[k].n[im] += sp[k].dn[im] * dtstep;
                    sp[k].E[im] += sp[k].dE[im] * dtstep;
                }
                for (int im = 0; im < NMESHP; ++im) {
                    sp[k].xn[im] += sp[k].dxn[im] * dtstep;
                    sp[k].xE[im] += sp[k].dxE[im] * dtstep;
                }
            }

            #pragma omp parallel for if(NMESHP > 20000)
            for (int im = 0; im < NMESHP; ++im) {
                // Electrons (energy follows density if Te is fixed)
                nr.ne[im] += dnr_cn.dne[im] * dtstep;
                nr.xne[im] += dnr_cn.dxne[im] * dtstep;
                if (fixedTe) {
                    Er.Ee[im] += 3.0 / 2.0 * dnr_cn.dne[im] * Tr.Te[im] * dtstep;
                    Er.xEe[im] += 3.0 / 2.0 * dnr_cn.dxne[im] * Tr.Te[im] * dtstep;
                }
                else {
                    Er.Ee[im] += dEr_cn.dEe[im] * dtstep;
                    Er.xEe[im] += dEr_cn.dxEe[im] * dtstep;
                }

                // Neutral H cannot drop below nevac; keep its temperature
                if (nr.nH[im] < nevac) {
                    if (nr.nH[im] > 0.0) {
                        const double f = nevac / nr.nH[im];
                        Er.EH[im] *= f;
                        nr.xnH[im] *= f;
                        Er.xEH[im] *= f;
                    }
                    else { // no meaningful ratio: use the pre-step temperature, gradients rebuilt below
                        const double Told = (nr_m1.nH[im] > 0.0) ? Er_m1.EH[im] / (3.0 / 2.0 * nr_m1.nH[im]) : Ta0;
                        Er.EH[im] = 3.0 / 2.0 * nevac * Told;
                        nr.xnH[im] = 0.0;
                        Er.xEH[im] = 0.0;
                    }
                    nr.nH[im] = nevac;
                }

                if (bimpur) {
                    nr.nCI[im] += (dnr_cn.dnCI[im]) * dtstep;
                    if (nr.nCI[im] < 0) {
                        cout << " '<0 ts' 10 " << im << " " << mytid << " " << scientific << setprecision(5) << dtstep << endl;
                    }
                    nr.nCII[im] += (dnr_cn.dnCII[im]) * dtstep;
                    if (nr.nCII[im] < 0) {
                        cout << " '<0 ts' 11 " << im << " " << mytid << " " << scientific << setprecision(5) << dtstep << endl;
                    }
                    nr.nCIII[im] += (dnr_cn.dnCIII[im]) * dtstep;
                    if (nr.nCIII[im] < 0) {
                        cout << " '<0 ts' 12 " << im << " " << mytid << " " << scientific << setprecision(5) << dtstep << endl;
                    }
                    nr.nCIV[im] += (dnr_cn.dnCIV[im]) * dtstep;
                    if (nr.nCIV[im] < 0) {
                        cout << " '<0 ts' 13 " << im << " " << mytid << " " << scientific << setprecision(5) << dtstep << endl;
                    }
                    nr.nCV[im] += (dnr_cn.dnCV[im]) * dtstep;
                    if (nr.nCV[im] < 0) {
                        cout << " '<0 ts' 14 " << im << " " << mytid << " " << scientific << setprecision(5) << dtstep << endl;
                    }

                    nr.xnCI[im] += (dnr_cn.dxnCI[im]) * dtstep;
                    nr.xnCII[im] += (dnr_cn.dxnCII[im]) * dtstep;
                    nr.xnCIII[im] += (dnr_cn.dxnCIII[im]) * dtstep;
                    nr.xnCIV[im] += (dnr_cn.dxnCIV[im]) * dtstep;
                    nr.xnCV[im] += (dnr_cn.dxnCV[im]) * dtstep;

                    // carbon densities cannot be lower than nevac (gradients are rebuilt below)
                    nr.nCI[im]   = std::max(nr.nCI[im],   nevac);
                    nr.nCII[im]  = std::max(nr.nCII[im],  nevac);
                    nr.nCIII[im] = std::max(nr.nCIII[im], nevac);
                    nr.nCIV[im]  = std::max(nr.nCIV[im],  nevac);
                    nr.nCV[im]   = std::max(nr.nCV[im],   nevac);
                }

            }

            floorDensity(nr.nHi, Er.EHi, nr.xnHi, Er.xEHi);
            floorDensity(nr.nH2i, Er.EH2i, nr.xnH2i, Er.xEH2i);
            floorDensity(nr.nH3i, Er.EH3i, nr.xnH3i, Er.xEH3i);
            floorDensity(nr.nHeII, Er.EHeII, nr.xnHeII, Er.xEHeII);
            floorDensity(nr.nHeIII, Er.EHeIII, nr.xnHeIII, Er.xEHeIII);

            // Quasi-neutrality sets the electron density
            for (int im = 0; im < NMESHP; ++im) {
                double neh = nr.nHi[im] + nr.nH2i[im] + nr.nH3i[im] + nr.nHeII[im] + 2.0 * nr.nHeIII[im];
                if (bimpur) {
                    neh += nr.nCII[im] + 2.0 * nr.nCIII[im] + 3.0 * nr.nCIV[im] + 4.0 * nr.nCV[im];
                }
                // HERE
                // cout << neh << endl;
                Er.Ee[im] = Er.Ee[im] * neh / nr.ne[im];
                nr.xne[im] = nr.xne[im] * neh / nr.ne[im];
                Er.xEe[im] = Er.xEe[im] * neh / nr.ne[im];
                nr.ne[im] = neh;
            }

            // Slopes are rebuilt from the values
            centralSlope(nr.xne, nr.ne);
            centralSlope(Er.xEe, Er.Ee);
            centralSlope(nr.xnH, nr.nH);
            centralSlope(Er.xEH, Er.EH);
            centralSlope(nr.xnH2, nr.nH2);
            centralSlope(Er.xEH2, Er.EH2);
            centralSlope(nr.xnHi, nr.nHi);
            centralSlope(Er.xEHi, Er.EHi);
            centralSlope(nr.xnH2i, nr.nH2i);
            centralSlope(Er.xEH2i, Er.EH2i);
            centralSlope(nr.xnH3i, nr.nH3i);
            centralSlope(Er.xEH3i, Er.EH3i);
            centralSlope(nr.xnHeI, nr.nHeI);
            centralSlope(Er.xEHeI, Er.EHeI);
            centralSlope(nr.xnHeII, nr.nHeII);
            centralSlope(Er.xEHeII, Er.EHeII);
            centralSlope(nr.xnHeIII, nr.nHeIII);
            centralSlope(Er.xEHeIII, Er.EHeIII);
            edgeSlope(nr.xne, nr.ne);
            edgeSlope(Er.xEe, Er.Ee);
            edgeSlope(nr.xnHi, nr.nHi);
            edgeSlope(Er.xEHi, Er.EHi);
            edgeSlope(nr.xnH2i, nr.nH2i);
            edgeSlope(Er.xEH2i, Er.EH2i);
            edgeSlope(nr.xnH3i, nr.nH3i);
            edgeSlope(Er.xEH3i, Er.EH3i);
            edgeSlope(nr.xnHeII, nr.nHeII);
            edgeSlope(Er.xEHeII, Er.EHeII);
            edgeSlope(nr.xnHeIII, nr.nHeIII);
            edgeSlope(Er.xEHeIII, Er.EHeIII);

            // Carbon gradients: rebuild from the (floored) densities, like the other species
            if (bimpur) {
                double *nC[]  = {nr.nCI.data(), nr.nCII.data(), nr.nCIII.data(), nr.nCIV.data(), nr.nCV.data()};
                double *xnC[] = {nr.xnCI.data(), nr.xnCII.data(), nr.xnCIII.data(), nr.xnCIV.data(), nr.xnCV.data()};
                for (int s = 0; s < 5; ++s) {
                    for (int im = 1; im < NMESHP - 1; ++im) {
                        xnC[s][im] = (nC[s][im + 1] - nC[s][im - 1]) / (aR[im + 1] - aR[im - 1]);
                    }
                    xnC[s][0] = (nC[s][1] - nC[s][0]) / (aR[1] - aR[0]);
                    xnC[s][NMESHP - 1] = (nC[s][NMESHP - 1] - nC[s][NMESHP - 2]) / (aR[NMESHP - 1] - aR[NMESHP - 2]);
                }
            }

            // Temperature limits (neutral H2 and He: wall temperature, no upper limit)
            const double none = 1e300;
            limitTemperature(nr.ne, Er.Ee, Er.xEe, 0.1, 1e3);
            limitTemperature(nr.nH, Er.EH, Er.xEH, 0.1, 1e3);
            limitTemperature(nr.nH2, Er.EH2, Er.xEH2, Ta0, none);
            limitTemperature(nr.nHi, Er.EHi, Er.xEHi, 0.1, 1e3);
            limitTemperature(nr.nH2i, Er.EH2i, Er.xEH2i, 0.1, 1e3);
            limitTemperature(nr.nH3i, Er.EH3i, Er.xEH3i, 0.1, 1e3);
            limitTemperature(nr.nHeI, Er.EHeI, Er.xEHeI, Ta0, none);
            limitTemperature(nr.nHeII, Er.EHeII, Er.xEHeII, 0.1, 1e3);
            limitTemperature(nr.nHeIII, Er.EHeIII, Er.xEHeIII, 0.1, 1e3);

            dtout += dtstep / Nloopsave; // calculate average time step for output to screen

            tmain += dtstep;

            AvTimeStep = (Nit * AvTimeStep + (dtstep)) / (Nit + 1);
            oldtstep = dtstep;
            olddaccur = daccur;

        }

        dtcalc = dt; //
        if (dtcalc < dtmin * tfact) {
            dtcalc = dtmin * tfact;
        }
        if (dtcalc > dtmax) {
            dtcalc = dtmax;
        } // (in case time step is larger than max allowed step, does happen...)

        if (tmain + dtcalc > tmainend) {
            dtcalc = tmainend - tmain;
        }

        dtnew = dtcalc;
        ++TimeStepCounter;

        if (isnan(nr.ne[0])) {
            cout << "\033[1;31m[ERROR] The electron density is nan\033[0m\n";
            cout << drval << "\n";
            cout << drval2 << "\n";
            cout << drval3 << "\n";
            tmain = tmainend;
        }
    }
}
