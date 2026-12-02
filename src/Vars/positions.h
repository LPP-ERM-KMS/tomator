#ifndef POSITIONS_H
#define POSITIONS_H

#include <vector>

#include "simparam.h"
#include <Eigen/Sparse>

extern std::vector<double> TLfa, TLfb, TLdfa, TLdfb;
extern std::vector<double> TRfb, TRfc, TRdfb, TRdfc;
extern std::vector<double> DLfaba, DLfabb;
extern std::vector<double> DLfbba, DLfbbb;
extern std::vector<double> DLdfaba, DLdfabb;
extern std::vector<double> DLdfbba, DLdfbbb;
extern std::vector<double> DRfbbb, DRfbbc;
extern std::vector<double> DRfcbb, DRfcbc;
extern std::vector<double> DRdfbbb, DRdfbbc;
extern std::vector<double> DRdfcbb, DRdfcbc;
extern std::vector<double> VLfava, VLfavb;
extern std::vector<double> VLfbva, VLfbvb;
extern std::vector<double> VLdfava, VLdfavb;
extern std::vector<double> VLdfbva, VLdfbvb;
extern std::vector<double> VRfbvb, VRfbvc;
extern std::vector<double> VRfcvb, VRfcvc;
extern std::vector<double> VRdfbvb, VRdfbvc;
extern std::vector<double> VRdfcvb, VRdfcvc;
extern std::vector<double> SLsa, SLsb;
extern std::vector<double> SRsb, SRsc;
extern std::vector<double> ELfa, ELfb, ELdfa, ELdfb;
extern std::vector<double> ERfb, ERfc, ERdfb, ERdfc;

extern std::vector<double> dTLfa, dTLfb, dTLdfa, dTLdfb;
extern std::vector<double> dTRfb, dTRfc, dTRdfb, dTRdfc;
extern std::vector<double> dDLfaba, dDLfabb;
extern std::vector<double> dDLfbba, dDLfbbb;
extern std::vector<double> dDLdfaba, dDLdfabb;
extern std::vector<double> dDLdfbba, dDLdfbbb;
extern std::vector<double> dDRfbbb, dDRfbbc;
extern std::vector<double> dDRfcbb, dDRfcbc;
extern std::vector<double> dDRdfbbb, dDRdfbbc;
extern std::vector<double> dDRdfcbb, dDRdfcbc;
extern std::vector<double> dVLfava, dVLfavb;
extern std::vector<double> dVLfbva, dVLfbvb;
extern std::vector<double> dVLdfava, dVLdfavb;
extern std::vector<double> dVLdfbva, dVLdfbvb;
extern std::vector<double> dVRfbvb, dVRfbvc;
extern std::vector<double> dVRfcvb, dVRfcvc;
extern std::vector<double> dVRdfbvb, dVRdfbvc;
extern std::vector<double> dVRdfcvb, dVRdfcvc;
extern std::vector<double> dSLsa, dSLsb;
extern std::vector<double> dSRsb, dSRsc;
extern std::vector<double> dELfa, dELfb, dELdfa, dELdfb;
extern std::vector<double> dERfb, dERfc, dERdfb, dERdfc;

extern std::vector<double> Br;
extern std::vector<double> aR;

extern Eigen::SparseMatrix<double, Eigen::RowMajor> Ts;
extern Eigen::SparseMatrix<double, Eigen::RowMajor> Ss;
extern Eigen::SparseMatrix<double, Eigen::RowMajor> Es;

#endif // POSITIONS_H
