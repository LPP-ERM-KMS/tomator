#include <vector>
#include "transport.h"

void transpCoef() { // called in Tomator1D.cpp
    #ifdef debug
    	double Dmin = 10000000.0;
        double Dmax = -1.0;
	std::vector<double> mfpiV(NMESHP, 0.0);
	std::vector<double> griV(NMESHP, 0.0);
	std::vector<double> nuiV(NMESHP, 0.0);
    #endif
    //double Z = 1.0;  // charge state
    if (btunedv) { // calculate prefactor Dfsave and Vfsave
        nefact = (nr.ne[ic]) / (necfix);

        if (btunevleft)                                                              // 1 for Bv scan
        {                                                                            // high density
            PIerrorV += 1.0 * (nr.ne[il] / nefact - nelfix) / nelfix * dtnew / tauV; // 0.0005
            PIerrorD += 1.0 * (nerfix - nr.ne[ir] / nefact) / nerfix * dtnew / tauD; // 0.005
        } else                                                                       // 0 for power scan
        {                                                                            // low density
            PIerrorV -= 1.0 * (nr.ne[ir] / nefact - nerfix) / nerfix * dtnew / tauV; // 0.0005
            PIerrorD += 1.0 * (nelfix - nr.ne[il] / nefact) / nelfix * dtnew / tauD; // 0.005
        }

        if (PIerrorV < -4.25) /////////////////
        {
            PIerrorV = -4.25;
        }
        if (PIerrorV > 20.0) {
            PIerrorV = 20.0;
        }
        if (PIerrorD < -0.99) /////////////////
        {
            PIerrorD = -0.99;
        }
        if (PIerrorD > 10.0) // 1.0*exp(-tmain/0.003)+0.2)
        {
            PIerrorD = 10.0; // *exp(-tmain/0.003)+0.2;
        }

        if (btunevleft) // Bv scan
        {
            Dfsave = 1.0 + max(-0.99, (0.2 * (nerfix - nr.ne[ir] / nefact) / nerfix + PIerrorD));
            Vfsave = (4.5 + PIerrorV);
            Dfsave = 0.3 * Dfsave;
            Vfsave = 0.3 * Vfsave;
        } else // power scan
        {
            Dfsave = max(0.1, (1.0 + PIerrorD) * (1.0 + 0.2 * (nelfix - nr.ne[il] / nefact) / nelfix));
            Vfsave = max(0.3, (4.5 + PIerrorV) * (1.0 - 0.5 * (nr.ne[ir] / nefact - nerfix) / nerfix));
            Dfsave = 0.3 * Dfsave;
            Vfsave = 0.3 * Vfsave;
        }
    }
    else // case of bDscaling or dDbohm
    { 
        PIerrorV = 0.0; 
        PIerrorD = 0.0; 
        Dfsave = Dfact;
        Vfsave = Vfact;
    }

    if (bVscaling) { // also used for btunedv
        for (int im = 0; im < NMESHP; ++im) {
            Vionh[im] = max(nr.ne[im] * Tr.Te[im] + nr.nHi[im] * Tr.THi[im] + nr.nH2i[im] * Tr.TH2i[im] + nr.nH3i[im] * Tr.TH3i[im] + nr.nHeII[im] * Tr.THeII[im] + nr.nHeIII[im] * Tr.THeIII[im], nr.ne[im] * 0.05) //(Ta0*2.0)
                        / nr.ne[im];
        }
    }

    if (bDscaling) { // also used for btunedv
        for (int im = 0; im < NMESHP; ++im) {
            mfpi = nr.nHi[im] * 9.79e5 * sqrt((Tr.Te[im] + Tr.THi[im] * nr.nHi[im] / nr.ne[im]) / 1.0) / max(colrate.nuHi[im], 1e4);
            gri = nr.nHi[im] * 1.02e2 / 1.0 * sqrt(1.0 * Tr.THi[im]) / Br[im] / 1e4; // cm
            nui = nr.nHi[im] * max(colrate.nuHi[im], 1e4);
            // ai = nr.nHi[im]*  8.254e3/1.0/(aR[im]/100.0)*(Tr.Te[im]+Tr.THi[im]*nr.nHi[im]/nr.ne[im])*11600.0 ;
            // if (im==90 & mytid==2) {cout << " 1.  " << mfpi/nr.nHi[im] << "   " << gri/nr.nHi[im] << "   " << nui << endl;}
            mfpi += nr.nH2i[im] * 9.79e5 * sqrt((Tr.Te[im] + Tr.TH2i[im] * nr.nH2i[im] / nr.ne[im]) / 2.0) / max(colrate.nuH2i[im], 1e4);
            gri += nr.nH2i[im] * 1.02e2 / 1.0 * sqrt(2.0 * Tr.TH2i[im]) / Br[im] / 1e4; // cm
            nui += nr.nH2i[im] * max(colrate.nuH2i[im], 1e4);
            // ai += nr.nH2i[im]*  8.254e3/2.0/(aR[im]/100.0)*(Tr.Te[im]+Tr.TH2i[im]*nr.nH2i[im]/nr.ne[im])*11600.0 ;
            // if (im==90 & mytid==2) {cout << "     " << mfpi << "   " << gri << "   " << nu << endl;}
            mfpi += nr.nH3i[im] * 9.79e5 * sqrt((Tr.Te[im] + Tr.TH3i[im] * nr.nH3i[im] / nr.ne[im]) / 3.0) / max(colrate.nuH3i[im], 1e4);
            gri += nr.nH3i[im] * 1.02e2 / 1.0 * sqrt(3.0 * Tr.TH3i[im]) / Br[im] / 1e4; // cm
            nui += nr.nH3i[im] * max(colrate.nuH3i[im], 1e4);
            // ai += nr.nH3i[im]*  8.254e3/3.0/(aR[im]/100.0)*(Tr.Te[im]+Tr.TH3i[im]*nr.nH3i[im]/nr.ne[im])*11600.0 ;
            // if (im==90 & mytid==2) {cout << "     " << mfpi << "   " << gri << "   " << nu << endl;}
            mfpi += nr.nHeII[im] * 9.79e5 * sqrt((Tr.Te[im] + Tr.THeII[im] * nr.nHeII[im] / nr.ne[im]) / 4.0) / max(colrate.nuHeII[im], 1e4);
            gri += nr.nHeII[im] * 1.02e2 / 1.0 * sqrt(4.0 * Tr.THeII[im]) / Br[im] / 1e4; // cm
            nui += nr.nHeII[im] * max(colrate.nuHeII[im], 1e4);
            // ai += nr.nHeII[im]*  8.254e3/4.0/(aR[im]/100.0)*(Tr.Te[im]+Tr.THeII[im]*nr.nHeII[im]/nr.ne[im])*11600.0 ;
            // if (im==90 & mytid==2) {cout << "     " << mfpi << "   " << gri << "   " << nu << endl;}
            mfpi += nr.nHeIII[im] * 9.79e5 * sqrt(2.0 * (Tr.Te[im] + Tr.THeIII[im] * nr.nHeIII[im] / nr.ne[im]) / 4.0) / max(colrate.nuHeIII[im], 1e4);
            gri += nr.nHeIII[im] * 1.02e2 / 2.0 * sqrt(4.0 * Tr.THeIII[im]) / Br[im] / 1e4; // cm
            nui += nr.nHeIII[im] * max(colrate.nuHeIII[im], 1e4);
            // ai += nr.nHeIII[im]*  8.254e3/4.0/(aR[im]/100.0)*(Tr.Te[im]+Tr.THeIII[im]*nr.nHeIII[im]/nr.ne[im])*11600.0 ;
            // if (im==90 & mytid==2) {cout << "     " << mfpi << "   " << gri << "   " << nu << endl;}
            mfpi = mfpi / (nr.nHi[im] + nr.nH2i[im] + nr.nH3i[im] + nr.nHeII[im] + nr.nHeIII[im]);
            gri = gri / (nr.nHi[im] + nr.nH2i[im] + nr.nH3i[im] + nr.nHeII[im] + nr.nHeIII[im]);
            nui = nui / (nr.nHi[im] + nr.nH2i[im] + nr.nH3i[im] + nr.nHeII[im] + nr.nHeIII[im]);
            // ai=ai/(nr.nHi[im]+nr.nH2i[im]+nr.nH3i[im]+nr.nHeII[im]+nr.nHeIII[im]);

            Dionh[im] = 0.333 * nui * mfpi * (gri + mfpi * Bh / Bt);

    	    #ifdef debug
		//cout << "MFPi = " << mfpi/100 << "[m]" << endl;
		mfpiV[im] = mfpi/100;
		//cout << "GRi = " << gri/100 << "[m]" << endl;
		griV[im] = gri/100;
		//cout << "NUi = " << nui << "[Hz]" << endl;
		nuiV[im] = nui;
		cout << "Dionh = " << Dionh[im]/10000 << "[m2/s]" << endl;
		cout << "Br = " << Br[im] << "[T]" << endl;
		cout << "Bh = " << Bh << "[T]" << endl;
		cout << "Bt = " << Bt << "[T]" << endl;
	    #endif
        }
    }

    // Dion rescaling
    if (bDfix) {
        for (int im = 0; im < NMESHP; ++im) {
            Dion[im] = Dfix;
            #ifdef debug
            if(Dion[im]>Dmax){
                Dmax = Dion[im];
            }
            if(Dion[im]<Dmin){
                Dmin = Dion[im];
            }
            #endif
        }
    } // END bDfix
    else if (bDscaling) { // also used for btunedv
        for (int im = 0; im < NMESHP; ++im) {
            Dion[im] = max(1e2, Dfsave * Dionh[im]);
            #ifdef debug
            if(Dion[im]>Dmax){
                Dmax = Dion[im];
            }
            if(Dion[im]<Dmin){
                Dmin = Dion[im];
            }
            #endif
        }
    } // END bDscaling
    else if (bDbohm) {
        // #pragma omp parallel for private(mfpi, gri, nui)
        for (int im = 0; im < NMESHP; ++im) {
            Dionh[im] = max(nr.ne[im] * Tr.Te[im] + nr.nHi[im] * Tr.THi[im] + nr.nH2i[im] * Tr.TH2i[im] + nr.nH3i[im] * Tr.TH3i[im] + nr.nHeII[im] * Tr.THeII[im] + nr.nHeIII[im] * Tr.THeIII[im], nr.ne[im] * 0.05) //(Ta0*2.0)
                        / nr.ne[im];
            #ifdef debug
            if(Dion[im]>Dmax){
                Dmax = Dion[im];
            }
            if(Dion[im]<Dmin){
                Dmin = Dion[im];
            }
            #endif
        }
        for (int im = 0; im < NMESHP; ++im) {
            Dion[im] = max(1e2, Dfsave * Dionh[im] / Br[im]);
            #ifdef debug
            if(Dion[im]>Dmax){
                Dmax = Dion[im];
            }
            if(Dion[im]<Dmin){
                Dmin = Dion[im];
            }
            #endif
        }
    } // END bDbohm

    // Vion rescaling
    if (bVfix) {
        for (int im = 0; im < NMESHP; ++im) {
            Vionh[im] = Vfix;
        }
        // cout << Vfix << endl;
    } // END bVfix
    else if (bVscaling) { // also used for btunedv
        // Vfsave = (1.0-1.0*exp(-tmain/5e-3))*Vfact*2.0/R;
        for (int im = 0; im < NMESHP; ++im) {
            if (veq == 8) { // Eq (8)
                Vionh[im] = Vfsave * 100.0 * Vionh[im] / Br[im];
            } else if (veq == 9) { // Eq (9)
                Vfsave = Vfsave * 2.0 / R;
                Vionh[im] = Vfsave * Dion[im];
            }
        }
    } // END bVscaling
    else { // Te dependency only --> there is no bool switch for this (yet)
        for (int im = 0; im < NMESHP; ++im) {
            Vionh[im] = Vfsave * 100.0 * Vionh[im];
        }
    }
    #ifdef debug
	cout << "Dfsave = " << Dfsave << "[-]" << endl;
	cout << "Min. diff. coeff. radial = " << Dmin/10000 << "[m2/s]; max. = " << Dmax/10000 << "[m2/s]" << endl;
    #endif

    if (bVscaling) { // also used for btunedv
        // weighted average over radius for Vion
        double nemax = nr.ne[0];
        double Temax = Tr.Te[0];
        for (int id = 1; id < NMESHP - 1; ++id) { // line integrated density
            nemax = max(nemax, nr.ne[id]);
            Temax = max(Temax, Tr.Te[id]);
        }
        Vionh[0] = 0.0;                           // Vionh[0]*nr.ne[0]*Tr.Te[0]*aR[0]*(aR[1]-aR[0])+Vionh[1]*nr.ne[1]*Tr.Te[1]*aR[1]*(aR[1]-aR[0]);//+Vionh[2]*nr.ne[2]*aR[2]*(aR[2]-aR[1]);
        Vionh[1] = 0.0;                           // nr.ne[0]*Tr.Te[0]*aR[0]*(aR[1]-aR[0]) + Tr.Te[1]*Tr.Te[1]*aR[1]*(aR[1]-aR[0]);// + nr.ne[2]*aR[2]*(aR[2]-aR[1]);
        for (int id = 2; id < NMESHP - 1; ++id) { // line integrated density
            if (nr.ne[id] > nemax / 5.0) {
                Vionh[0] += Vionh[id] * nr.ne[id] * Tr.Te[id] * aR[id];
                Vionh[1] += nr.ne[id] * Tr.Te[id] * aR[id]; // inteprof += 2.0*b*pi*0.5*(eprof[id]+eprof[id+1])*(pow(aR[id+1],2.0)-pow(aR[id],2.0)); // 20181016
            }
        }
        Vionh[0] = (Vionh[0] / Vionh[1]);
        for (int id = 1; id < NMESHP - 1; ++id) { // line integrated density
            Vionh[id] = Vionh[0];
        }
    }
    // no convection if density is below the vacuum density
    #pragma omp parallel for if(NMESHP > 20000)
    for (int im = 0; im < NMESHP; ++im) {
        // Vion[im] = Vionh[im] * pow(1.0 + (nevac / nr.ne[im]), -0.66) * pow(1.0 + (nevac / bnion(im * 2)), -0.66); // switch of convection if density ne or nion is low
        Vion[im] = Vionh[im] * pow(1.0 + (nevac / nr.ne[im]), -0.66); // removed bnion as it is very low since transpcoeffs is now called only once
    }

    // consider to remove this two lines below as they do not seem to do much... 
    //Vion[0] = 0.0;
    //Vion[1] = Vion[1] / 2.0;

    // cout << "Dion[cc] = "  << Dion[cc] << ",  Vion[cc] = " << Vion[cc] << endl;
}
