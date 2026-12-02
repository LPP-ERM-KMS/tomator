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
            std::cout << "\033[1;33m[Warning]: TOMASIC: cannot create " << rfdir.string() << " (" << ec.message()
                      << "), using a temporary folder instead\033[0m" << std::endl;
        }
    }
    if (dir.empty()) {
        const char *tmp = std::getenv("TMPDIR");
        std::string tmpl = std::string(tmp ? tmp : "/tmp") + "/tomasic_XXXXXX";
        std::vector<char> buf(tmpl.begin(), tmpl.end());
        buf.push_back('\0');
        if (mkdtemp(buf.data()) == nullptr) {
            std::cerr << "\033[1;31m[ERROR] TOMASIC: cannot create work directory " << tmpl << "\033[0m" << std::endl;
            exit(EXIT_FAILURE);
        }
        dir = buf.data();
    }
    std::cout << "TOMASIC work directory: " << dir << std::endl;
    return dir;
}

static void tomasicFail(const std::string &msg) {
    std::cerr << "\033[1;31m[ERROR] TOMASIC: " << msg << "\033[0m" << std::endl;
    exit(EXIT_FAILURE);
}

void bTOMASIC_func(const double &freq) {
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
    const std::string script = std::string(src) + "/src/External/2D1DTOMAS.py";
    std::ostringstream command;
    command << "python \"" << script << "\" --workdir \"" << workdir << "\" --R0 " << R / 100.0 << " --Ra " << a / 100.0 // geometry in m
            << " --maxh " << rf_maxh << " --refinements " << rf_refinements;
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
            std::cout << "\033[1;33m[Warning]: TOMASIC: could not keep a copy of " << powerFile << " (" << ec.message() << ")\033[0m"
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
