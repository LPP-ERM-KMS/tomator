#include "coupledpower.h"
#include "../Vars/simparam.h"
#include "transport.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <filesystem>

// pyRFplasma couplings: bTOMASIC (2D or 1D IC solver) and bTOMASEC_ARTHUR (1D EC solver).

// One work directory per run, so parallel runs never share files. Chosen on first use:
//  1. $TOMATOR_RF_WORKDIR if set;
//  2. otherwise next to the results file: <results>_rf/ (e.g. Res_20261202_101500_rf/),
//     so the RF exchange files stay with the run;
//  3. if that cannot be created, a private folder under $TMPDIR (or /tmp).
static const std::string &tomasicWorkDir() {
    static std::string dir;
    if (!dir.empty()) return dir;

    if (const char *forced = std::getenv("TOMATOR_RF_WORKDIR")) {
        dir = forced;
        mkdir(dir.c_str(), 0700); // fine if it already exists
    }
    else if (!sOutputfolder.empty()) {
        const std::filesystem::path results(sOutputfolder);
        const std::filesystem::path rfdir = results.parent_path() / (results.stem().string() + "_rf");
        std::error_code ec;
        std::filesystem::create_directories(rfdir, ec);
        if (!ec && std::filesystem::is_directory(rfdir)) {
            dir = std::filesystem::absolute(rfdir).lexically_normal().string();
        }
        else {
            std::cout << "\033[1;33m[Warning]: RF: cannot create " << rfdir.string() << " (" << ec.message()
                      << "), using a temporary folder instead\033[0m" << std::endl;
        }
    }
    if (dir.empty()) {
        const char *tmp = std::getenv("TMPDIR");
        std::string tmpl = std::string(tmp ? tmp : "/tmp") + "/tomasic_XXXXXX";
        std::vector<char> buf(tmpl.begin(), tmpl.end());
        buf.push_back('\0');
        if (mkdtemp(buf.data()) == nullptr) {
            std::cerr << "\033[1;31m[ERROR] RF: cannot create work directory " << tmpl << "\033[0m" << std::endl;
            exit(EXIT_FAILURE);
        }
        dir = buf.data();
    }
    std::cout << "RF (pyRFplasma) work directory: " << dir << std::endl;
    return dir;
}

static std::string rfTag = "RF"; // module name used in messages

static void tomasicFail(const std::string &msg) {
    std::cerr << "\033[1;31m[ERROR] " << rfTag << ": " << msg << "\033[0m" << std::endl;
    exit(EXIT_FAILURE);
}

// Largest relative change since the last RF call of the profiles written to DensAndTemp.csv.
// Energies stand for the temperatures, so that near-empty regions do not count; for the same
// reason a value below 1% of the maximum of its profile is compared with that 1%.
double rfInputChange() {
    double change = 0.0;
    auto compare = [&](const Vec &last, const Vec &now) {
        const double small = 0.01 * *std::max_element(last.begin(), last.end());
        for (int im = 0; im < NMESHP; ++im)
            change = std::max(change, std::fabs(now[im] - last[im]) / std::max(last[im], small));
    };
    for (Vec DENS::*n : {&DENS::ne, &DENS::nHi, &DENS::nH, &DENS::nH2}) compare(nRF_save.*n, nr.*n);
    for (Vec ENER::*E : {&ENER::Ee, &ENER::EHi}) compare(ERF_save.*E, Er.*E);
    return change;
}

// Shared by all pyRFplasma couplings: write the profiles, run the Python script
// src/External/<scriptName> with --workdir/--R0/--Ra and extraArgs, check and read its
// PowerDeposition.csv (eP, HP: W per Tomator cell), keep copies if asked (rf_keep_every)
// and convert to the PRF arrays (eV/cm^3 s).
static void runPyRFplasma(const std::string &tag, const std::string &scriptName, const std::string &extraArgs,
                          const double &freq) {
    rfTag = tag;
    const std::string &workdir = tomasicWorkDir();
    const std::string densFile = workdir + "/DensAndTemp.csv";
    const std::string powerFile = workdir + "/PowerDeposition.csv";
    const std::string debugFile = workdir + "/TomatorArrays.csv";

    //# Write density and temperature profiles for the RF solver
    std::ofstream csvwritefile(densFile);
    if (!csvwritefile) tomasicFail("cannot write " + densFile);
    csvwritefile << "Ra,Ne,Te,nHi,THi,nH,nH2," << freq << "," << Prf << "\n";
    for (int i = 0; i < NMESHP; i++) {
        csvwritefile << aR[i] << ","
                     << nr.ne[i] << "," << Tr.Te[i] << ","    // e
                     << nr.nHi[i] << "," << Tr.THi[i] << ","  // H+
                     << nr.nH[i] << "," << nr.nH2[i] << "\n"; // H and H2
    }
    csvwritefile.close();

    //# Run the RF solver; never reuse an old result
    std::remove(powerFile.c_str());

    const char *src = std::getenv("TOMATORSOURCE");
    if (!src) tomasicFail("environment variable TOMATORSOURCE not set");
    const std::string script = std::string(src) + "/src/External/" + scriptName;
    std::ostringstream command;
    command << "python \"" << script << "\" --workdir \"" << workdir << "\" --R0 " << R / 100.0 << " --Ra " << a / 100.0 // geometry in m
            << " " << extraArgs;
    const int status = system(command.str().c_str());
    if (status == -1 || !WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        tomasicFail("RF solver failed (status " + std::to_string(status) + "), see " + workdir + "/pyrfplasma.log. Command: " + command.str());
    }

    //# Read the result: header line, then one row per mesh point
    std::ifstream myFile(powerFile);
    if (!myFile.is_open()) tomasicFail("RF solver did not write " + powerFile);

    std::vector<std::pair<std::string, std::vector<double>>> result;
    std::string line, colname;
    double val;

    if (std::getline(myFile, line)) {
        std::stringstream ss(line);
        while (std::getline(ss, colname, ',')) {
            result.push_back({colname, std::vector<double>{}});
        }
    }
    if (result.size() < 2) tomasicFail(powerFile + " needs at least 2 columns (eP, HP)");

    while (std::getline(myFile, line)) {
        std::stringstream ss(line);
        size_t colIdx = 0;
        while (ss >> val) {
            if (colIdx >= result.size()) tomasicFail(powerFile + " has more values than header columns");
            result[colIdx].second.push_back(val);
            if (ss.peek() == ',') ss.ignore();
            colIdx++;
        }
    }
    for (int c = 0; c < 2; ++c) {
        if ((int)result[c].second.size() != NMESHP) {
            tomasicFail(powerFile + ": column '" + result[c].first + "' has " + std::to_string(result[c].second.size()) +
                        " rows, expected NMESHP = " + std::to_string(NMESHP));
        }
    }
    myFile.close();

    //# Optionally keep a copy of every rf_keep_every-th result (PowerDeposition.csv itself is
    //  overwritten by the next call), named by call number and simulation time
    static long rfCall = 0;
    ++rfCall;
    if (rf_keep_every > 0 && rfCall % rf_keep_every == 0) {
        char name[96];
        snprintf(name, sizeof(name), "/PowerDeposition_%05ld_t%.6e.csv", rfCall, tmain);
        std::error_code ec;
        std::filesystem::copy_file(powerFile, workdir + name, std::filesystem::copy_options::overwrite_existing, ec);
        if (ec) {
            std::cout << "\033[1;33m[Warning]: " << rfTag << ": could not keep a copy of " << powerFile << " (" << ec.message() << ")\033[0m"
                      << std::endl;
        }
    }

    //# Convert W per mesh point to eV/(cm^3 s): divide by the volume of each cell.
    // Cell = toroidal ring of width dr times the vertical chord of the (elliptic) cross-section
    // with horizontal half-axis a and vertical half-axis b, centred at R.
    std::vector<double> ScaleFactor(NMESHP);
    #pragma omp parallel for
    for (int i = 0; i < NMESHP; ++i) {
        const double r1 = aR[i];
        const double r2 = (i < NMESHP - 1) ? aR[i + 1] : aR[i] + (aR[i] - aR[i - 1]); // last cell: same width as previous
        const double FlatArea = pi * (r2 * r2 - r1 * r1);
        const double x = std::min(std::fabs(aR[i] - R), a - 1.0); // stay 1 cm inside the wall
        const double CutCircleHeight = 2.0 * b * sqrt(1.0 - pow(x / a, 2.0));
        ScaleFactor[i] = 6.241509074461e18 / (CutCircleHeight * FlatArea); // W per meshpoint to eV/cm^3s
    }
    for (int id = 0; id < NMESHP; ++id) {
        PRFe_array[id] = ScaleFactor[id] * result[0].second[id];  //(eV/cm^3s)
        PRFHi_array[id] = ScaleFactor[id] * result[1].second[id]; //(eV/cm^3s)
        PRFH2i_array[id] = 0.0;
        PRFH3i_array[id] = 0.0;
        PRFHeII_array[id] = 0.0;
        PRFHeIII_array[id] = 0.0;
    }

    //# Debug output, to check the conversion
    std::ofstream csvwritedebugfile(debugFile);
    csvwritedebugfile << "id,aR[id],PRFe,PRFHi,nH,nH_2\n";
    for (int i = 0; i < NMESHP; i++) {
        csvwritedebugfile << i << "," << aR[i] << ","
                          << PRFe_array[i] << "," << PRFHi_array[i] << ","
                          << nr.nH[i] << "," << nr.nH2[i] << "\n";
    }
    csvwritedebugfile.close();
}

//////////////////////////////////////////
// IC: 2D (default) or 1D pyRFplasma solver
//////////////////////////////////////////
void bTOMASIC_func(const double &freq) {
    std::ostringstream extra;
    if (rf_ic_solver == "1D") {
        // freq in Hz, Bt in T at R0 (sets the coil current), Rant: antenna position in m
        extra << "--Bt " << Bt << " --Rant " << Rant / 100.0;
        runPyRFplasma("TOMASIC (1D)", "1DTOMASIC.py", extra.str(), freq);
    }
    else if (rf_ic_solver == "2D") {
        if (rf_ic_reduction != "midplane" && rf_ic_reduction != "height") {
            rfTag = "TOMASIC (2D)";
            tomasicFail("unknown rf_ic_reduction \"" + rf_ic_reduction + "\" (use \"midplane\" or \"height\")");
        }
        extra << "--maxh " << rf_maxh << " --refinements " << rf_refinements << " --reduction " << rf_ic_reduction;
        runPyRFplasma("TOMASIC (2D)", "2D1DTOMAS.py", extra.str(), freq);
    }
    else {
        rfTag = "TOMASIC";
        tomasicFail("unknown rf_ic_solver \"" + rf_ic_solver + "\" (use \"1D\" or \"2D\")");
    }
}

//////////////////////////////////////////
// EC: 1D pyRFplasma solver (Arthur)
//////////////////////////////////////////
void bTOMASEC_ARTHUR_func(const double &freq) {
    rfTag = "TOMASEC_ARTHUR";
    if (bTOMASIC) {
        // both would write the same PRF arrays; the second would silently replace the first
        tomasicFail("bTOMASIC and bTOMASEC_ARTHUR cannot both be on");
    }
    if (ec_polarisation != "X" && ec_polarisation != "O") {
        tomasicFail("unknown ec_polarisation \"" + ec_polarisation + "\" (use \"X\" or \"O\")");
    }
    std::ostringstream extra;
    // freq in Hz, Bt in T at R0 (sets the coil current)
    extra << "--Bt " << Bt << " --polarisation " << ec_polarisation << " --maxh " << ec_maxh;
    runPyRFplasma("TOMASEC_ARTHUR", "1DTOMASEC.py", extra.str(), freq);
}
