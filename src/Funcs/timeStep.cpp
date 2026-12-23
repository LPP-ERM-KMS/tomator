#include "timeStep.h"
#include "implicitCollisions.h"
#include "../Vars/species.h"

namespace {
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
void rebuildSlope(Vec &xv, const Vec &v) {
    const int e = NMESHP - 1;
    xv[0] = (v[1] - v[0]) / (aR[1] - aR[0]);
    for (int im = 1; im < e; ++im) xv[im] = (v[im + 1] - v[im - 1]) / (aR[im + 1] - aR[im - 1]);
    xv[e] = (v[e] - v[e - 1]) / (aR[e] - aR[e - 1]);
}
void add(Vec &v, const Vec &rate, double dtstep) {
    for (int im = 0; im < NMESHP; ++im) v[im] += rate[im] * dtstep;
}
// A density cannot drop below nevac; it keeps its temperature (that before the step if n <= 0)
void floorDensity(const Species &s) {
    for (int im = 0; im < NMESHP; ++im) {
        double &n = (*s.n)[im];
        if (n < nevac) {
            if (s.E) (*s.E)[im] = nevac * (n > 0.0 ? (*s.E)[im] / n : ENERGY_FACTOR * (*s.T)[im]);
            n = nevac;
        }
    }
}
void limitTemperature(const Species &s) {
    for (int im = 0; im < NMESHP; ++im) {
        double &E = (*s.E)[im];
        const double E1eV = ENERGY_FACTOR * (*s.n)[im]; // energy at 1 eV
        const double T = E / E1eV;
        if (T < s.Tmin || T > s.Tmax) {
            (*s.xE)[im] *= E1eV * Ta0 / E;
            E = E1eV * (T < s.Tmin ? s.Tmin : s.Tmax);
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

    //double tfact = (1.0 - 0.99 * exp(-tmain / 1e-4));
    double tfact = 1.0;

    while (success == 0) {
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

        solverAb_x();
        if (bcoll && btranspions && btranspneut) implicitCollisions(); // species without transport are frozen

        // Fastest relative change of any density or energy, and of any slope
        drmax = 0.0; // global: drmaxold (top of loop) must see this value next iteration
        drmax4 = 0.0;
        for (const Species &s : species()) {
            drmax = std::max(drmax, maxRate(*s.dn, *s.n));
            drmax4 = std::max(drmax4, maxSlopeRate(*s.dn, *s.n));
            if (s.E) {
                drmax = std::max(drmax, maxRate(*s.dE, *s.E));
                drmax4 = std::max(drmax4, maxSlopeRate(*s.dE, *s.E));
            }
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
            // One step size for all species and points (conservative). On a forced step
            // (dtnew <= dtmin or dtfix) a species whose density AND energy would both change
            // by more than accur limits the step globally, instead of being advanced locally
            // by a smaller dt while tmain advances by dtnew.
            double dtstep = dtnew;
            for (const Species &s : species()) {
                if (!s.E) continue;
                for (int im = 0; im < NMESHP; ++im) {
                    const double n = (*s.n)[im], dn = (*s.dn)[im];
                    // A density already at the floor (nevac) that still decreases is clamped below, so its
                    // relative change never gets smaller and must not limit the step
                    if (n <= nevac * (1.0 + 1e-9) && dn < 0.0) continue;
                    const double dtn = accur * std::fabs(n / dn);
                    const double dtE = accur * std::fabs((*s.E)[im] / (*s.dE)[im]);
                    if (dtn > 0.0 && dtE > 0.0 && std::max(dtn, dtE) < dtnew)
                        dtstep = std::min({dtstep, dtn, dtE});
                }
            }
            // Safety net against stalling: never go below 1e-3*dtmin (still the same step everywhere)
            const double dtstepmin = 1.0e-3 * dtmin * tfact;
            if (dtstep < dtnew) {
                if (dtstep < dtstepmin) dtstep = std::min(dtstepmin, dtnew);
                cout << "\033[1;33m[timeStep] forced step reduced globally: dt = " << scientific << setprecision(3)
                     << dtstep << " (dtnew = " << dtnew << ") at t = " << tmain << "\033[0m" << endl;
            }

            if (fixedTe)
                for (int im = 0; im < NMESHP; ++im) dEr_cn.dEe[im] = ENERGY_FACTOR * dnr_cn.dne[im] * Tr.Te[im];

            for (const Species &s : species()) {
                add(*s.n, *s.dn, dtstep);
                if (s.E) add(*s.E, *s.dE, dtstep);
                if (s.z >= 0 && !s.nwall) floorDensity(s);
            }
            // Quasi-neutrality sets the electron density, at constant temperature
            for (int im = 0; im < NMESHP; ++im) {
                double ne = 0.0;
                for (const Species &s : species())
                    if (s.z > 0) ne += s.z * (*s.n)[im];
                Er.Ee[im] *= ne / nr.ne[im];
                nr.ne[im] = ne;
            }
            for (const Species &s : species()) {
                rebuildSlope(*s.xn, *s.n);
                if (s.E) {
                    rebuildSlope(*s.xE, *s.E);
                    limitTemperature(s);
                }
            }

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
