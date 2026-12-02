#include "fileHandler.h"

#include <cstdlib>
#include <initializer_list>

void infile(string name) {

    // Construct the input filename
    std::ifstream myInputFile(name);
    cout << "Reading from file: " << name << endl;
    if (!myInputFile.is_open()) {
        std::cerr << "Failed to open file: " << name << std::endl;
        return;
    }

    std::string line;
    std::vector<std::vector<double>> allData;
    bool isFirstLine = true;                 // Flag to determine if we are at the first line
    std::map<std::string, size_t> headerMap; // Map to associate headers with column indices
    size_t columnIndex = 0;

    while (getline(myInputFile, line)) {
        std::istringstream iss(line);
        std::string value;
        std::vector<double> lineData;

        if (isFirstLine) {
            // Process the header line
            while (getline(iss, value, ',')) {
                headerMap[value] = columnIndex++;
            }
            isFirstLine = false; // Reset the flag after reading the header
            continue;            // Skip the rest of the loop to avoid processing headers as data
        }


        columnIndex = 0; // Reset columnIndex for each new line of data
        while (getline(iss, value, ',')) {
            try {
                // Convert value to double and add to lineData
                lineData.push_back(std::stod(value));
            } catch (const std::invalid_argument &e) {
                cerr << "Invalid argument for stod, value: " << value << " at column index " << columnIndex << endl;
                // Handle the error, possibly by skipping the line or setting a default value
            }
            columnIndex++;
        }

        // Check if this line's tmain is the latest one
        if (!lineData.empty() && lineData[0] > tmain) {
            tmain = lineData[0];
            allData.clear(); // Clear previous data as we found a new latest time
        }

        if (lineData[0] == tmain) {
            allData.push_back(lineData); // Add data for the current latest tmain
        }
    }

    if (allData.empty()) {
        cerr << "Restart file " << name << " contains no data rows" << endl;
        exit(EXIT_FAILURE);
    }
    if ((int)allData.size() != NMESHP) {
        cerr << "Restart file " << name << " has " << allData.size()
             << " rows at tmain, expected NMESHP = " << NMESHP << endl;
        exit(EXIT_FAILURE);
    }

    // Column lookup: try each name in order, abort if none exists.
    // (std::map::operator[] would silently return column 0 = tmain.)
    auto col = [&](std::initializer_list<const char *> names) -> size_t {
        for (const char *n : names) {
            auto it = headerMap.find(n);
            if (it != headerMap.end()) return it->second;
        }
        cerr << "Restart file " << name << " is missing column '" << *names.begin() << "'" << endl;
        exit(EXIT_FAILURE);
    };

    // Destination array and accepted column names. The writer labels the
    // derivatives "d*" (dne, dEe, dnH, ...); older files used "x*".
    struct Field {
        double *dest;
        std::initializer_list<const char *> names;
    };
    const Field fields[] = {
        {nr.ne.data(), {"ne"}},           {Er.Ee.data(), {"Ee"}},
        {nr.xne.data(), {"dne", "xne"}},  {Er.xEe.data(), {"dEe", "xEe"}},
        {nr.nH.data(), {"nH"}},           {Er.EH.data(), {"EH"}},
        {nr.xnH.data(), {"dnH", "xnH"}},  {Er.xEH.data(), {"dEH", "xEH"}},
        {nr.nH2.data(), {"nH2"}},         {Er.EH2.data(), {"EH2"}},
        {nr.xnH2.data(), {"dnH2", "xnH2"}}, {Er.xEH2.data(), {"dEH2", "xEH2"}},
        {nr.nHi.data(), {"nHi"}},         {Er.EHi.data(), {"EHi"}},
        {nr.xnHi.data(), {"dnHi", "xnHi"}}, {Er.xEHi.data(), {"dEHi", "xEHi"}},
        {nr.nH2i.data(), {"nH2i"}},       {Er.EH2i.data(), {"EH2i"}},
        {nr.xnH2i.data(), {"dnH2i", "xnH2i"}}, {Er.xEH2i.data(), {"dEH2i", "xEH2i"}},
        {nr.nH3i.data(), {"nH3i"}},       {Er.EH3i.data(), {"EH3i"}},
        {nr.xnH3i.data(), {"dnH3i", "xnH3i"}}, {Er.xEH3i.data(), {"dEH3i", "xEH3i"}},
        {nr.nHeI.data(), {"nHeI"}},       {Er.EHeI.data(), {"EHeI"}},
        {nr.xnHeI.data(), {"dnHeI", "xnHeI"}}, {Er.xEHeI.data(), {"dEHeI", "xEHeI"}},
        {nr.nHeII.data(), {"nHeII"}},     {Er.EHeII.data(), {"EHeII"}},
        {nr.xnHeII.data(), {"dnHeII", "xnHeII"}}, {Er.xEHeII.data(), {"dEHeII", "xEHeII"}},
        {nr.nHeIII.data(), {"nHeIII"}},   {Er.EHeIII.data(), {"EHeIII"}},
        {nr.xnHeIII.data(), {"dnHeIII", "xnHeIII"}}, {Er.xEHeIII.data(), {"dEHeIII", "xEHeIII"}},
        {nr.nCI.data(), {"nCI"}},         {nr.xnCI.data(), {"xnCI"}},
        {nr.nCII.data(), {"nCII"}},       {nr.xnCII.data(), {"xnCII"}},
        {nr.nCIII.data(), {"nCIII"}},     {nr.xnCIII.data(), {"xnCIII"}},
        {nr.nCIV.data(), {"nCIV"}},       {nr.xnCIV.data(), {"xnCIV"}},
        {nr.nCV.data(), {"nCV"}},         {nr.xnCV.data(), {"xnCV"}},
    };

    // Save the data to the global variables
    for (const Field &f : fields) {
        const size_t c = col(f.names);
        for (int im = 0; im < NMESHP; ++im) {
            if (c >= allData[im].size()) {
                cerr << "Restart file " << name << ": row " << im << " is too short for column '"
                     << *f.names.begin() << "'" << endl;
                exit(EXIT_FAILURE);
            }
            f.dest[im] = allData[im][c];
        }
    }

    tmain = allData[0][col({"tmain"})];

    dtnew = dtinit;

    myInputFile.close();
    cnt_loop = (int)ceil(tmain / dtsave) + 1;

    return;
}

void writeToOutFile(ofstream *outFile, char *timestamp) {

    *outFile << "tmain,RadialPositions,"
             << "ne,Ee,dne,dEe,nue,"
             << "nH,EH,dnH,dEH,nuH,"
             << "nH2,EH2,dnH2,dEH2,nuH2,"
             << "nHi,EHi,dnHi,dEHi,nuHi,"
             << "nH2i,EH2i,dnH2i,dEH2i,nuH2i,"
             << "nH3i,EH3i,dnH3i,dEH3i,nuH3i,"
             << "nHeI,EHeI,dnHeI,dEHeI,nuHeI,"
             << "nHeII,EHeII,dnHeII,dEHeII,nuHeII,"
             << "nHeIII,EHeIII,dnHeIII,dEHeIII,nuHeIII,"
             << "nCI,xnCI,"
             << "nCII,xnCII,"
             << "nCIII,xnCIII,"
             << "nCIV,xnCIV,"
             << "nCV,xnCV,"
             << "PRFe,PRFHi,PRFH2i,PRFH3i,PRFHeII,PRFHeIII,"
             << "tnew" << endl;
             // << "WallTime" << endl;
    return;
}

void writeLast(ofstream *outFile, double tstartcalculation, double currentTime) {
    cout << scientific << setprecision(5) << "Average loop time = " << AverageTimer << "\n"
         << "Average collision time = " << ColTimer << "\n"
         << "Average parallel time = " << ParTimer << "\n"
         << "Average RF time = " << RFTimer << "\n"
         << "Average time step time = " << TimeStepTimer << endl;
    cout << scientific << setprecision(5) << "Average Time Step = " << AvTimeStep << endl;
    double calctime = currentTime - tstartcalculation;
    cout << "time to reach " << tmain << " was " << calctime << endl;

    ////////////////////////////////////////////////////
    //// Write last result
    ////////////////////////////////////////////////////
    cnt_save = 0;
    if ((cnt_save == 0) & !(isnan(nr.ne[0]))) {
        for (int im = 0; im < NMESHP; ++im) {
            outFile->fill(' ');
            outFile->width(3);
            *outFile << scientific << setprecision(6)
                     << tmain << "," << aR[im]
                     << "," << nr.ne[im] << "," << Er.Ee[im] << "," << nr.xne[im] << "," << Er.xEe[im] << "," << colrateRF.nue[im]
                     << "," << nr.nH[im] << "," << Er.EH[im] << "," << nr.xnH[im] << "," << Er.xEH[im] << "," << colrate.nuH[im]
                     << "," << nr.nH2[im] << "," << Er.EH2[im] << "," << nr.xnH2[im] << "," << Er.xEH2[im] << "," << colrate.nuH2[im]
                     << "," << nr.nHi[im] << "," << Er.EHi[im] << "," << nr.xnHi[im] << "," << Er.xEHi[im] << "," << colrateRF.nuHi[im]
                     << "," << nr.nH2i[im] << "," << Er.EH2i[im] << "," << nr.xnH2i[im] << "," << Er.xEH2i[im] << "," << colrateRF.nuH2i[im]
                     << "," << nr.nH3i[im] << "," << Er.EH3i[im] << "," << nr.xnH3i[im] << "," << Er.xEH3i[im] << "," << colrateRF.nuH3i[im]
                     << "," << nr.nHeI[im] << "," << Er.EHeI[im] << "," << nr.xnHeI[im] << "," << Er.xEHeI[im] << "," << colrate.nuHeI[im]
                     << "," << nr.nHeII[im] << "," << Er.EHeII[im] << "," << nr.xnHeII[im] << "," << Er.xEHeII[im] << "," << colrateRF.nuHeII[im]
                     << "," << nr.nHeIII[im] << "," << Er.EHeIII[im] << "," << nr.xnHeIII[im] << "," << Er.xEHeIII[im] << "," << colrateRF.nuHeIII[im]
                     << "," << nr.nCI[im] << "," << nr.xnCI[im]
                     << "," << nr.nCII[im] << "," << nr.xnCII[im]
                     << "," << nr.nCIII[im] << "," << nr.xnCIII[im]
                     << "," << nr.nCIV[im] << "," << nr.xnCIV[im]
                     << "," << nr.nCV[im] << "," << nr.xnCV[im]
                     << "," << PRFe_id[im]
                     << "," << PRFHi_id[im]
                     << "," << PRFH2i_id[im]
                     << "," << PRFH3i_id[im]
                     << "," << PRFHeII_id[im]
                     << "," << PRFHeIII_id[im];
            // if (bnefix) {
            //     *outFile << scientific << setprecision(6)
            //              << "       " << PIerrorV
            //              << "    " << PIerrorD
            //              << "    " << PIerrorP
            //              << "       " << Vfsave
            //              << "    " << Dfsave
            //              << "    " << pecabs;
            // }
            // if (bkipt) {
            //     *outFile << scientific << setprecision(6)
            //              << "    " << PRFe_id[im] << " " << PRFHi_id[im] << " " << PRFH2i_id[im] << " " << PRFH3i_id[im] << " " << PRFHeII_id[im] << " " << PRFHeIII_id[im];
            // }
            *outFile << scientific << setprecision(6)
                     // << "    " << dtnew << "    " << omp_get_wtime()-tstartcalculation << "    " << minstopcrit << "    " << dtRF << endl;
                     << "," << dtnew << endl;
        }
    }
}

void writePhysicalStates(ofstream *outFile) {
    for (int im = 0; im < NMESHP; ++im) {
        outFile->fill(' ');
        outFile->width(3);
        *outFile << scientific << setprecision(6)
                 << tmain << "," << aR[im]
                 << "," << nr.ne[im] << "," << Er.Ee[im] << "," << nr.xne[im] << "," << Er.xEe[im] << "," << colrateRF.nue[im]
                 << "," << nr.nH[im] << "," << Er.EH[im] << "," << nr.xnH[im] << "," << Er.xEH[im] << "," << colrate.nuH[im]
                 << "," << nr.nH2[im] << "," << Er.EH2[im] << "," << nr.xnH2[im] << "," << Er.xEH2[im] << "," << colrate.nuH2[im]
                 << "," << nr.nHi[im] << "," << Er.EHi[im] << "," << nr.xnHi[im] << "," << Er.xEHi[im] << "," << colrateRF.nuHi[im]
                 << "," << nr.nH2i[im] << "," << Er.EH2i[im] << "," << nr.xnH2i[im] << "," << Er.xEH2i[im] << "," << colrateRF.nuH2i[im]
                 << "," << nr.nH3i[im] << "," << Er.EH3i[im] << "," << nr.xnH3i[im] << "," << Er.xEH3i[im] << "," << colrateRF.nuH3i[im]
                 << "," << nr.nHeI[im] << "," << Er.EHeI[im] << "," << nr.xnHeI[im] << "," << Er.xEHeI[im] << "," << colrate.nuHeI[im]
                 << "," << nr.nHeII[im] << "," << Er.EHeII[im] << "," << nr.xnHeII[im] << "," << Er.xEHeII[im] << "," << colrateRF.nuHeII[im]
                 << "," << nr.nHeIII[im] << "," << Er.EHeIII[im] << "," << nr.xnHeIII[im] << "," << Er.xEHeIII[im] << "," << colrateRF.nuHeIII[im]
                 << "," << nr.nCI[im] << "," << nr.xnCI[im]
                 << "," << nr.nCII[im] << "," << nr.xnCII[im]
                 << "," << nr.nCIII[im] << "," << nr.xnCIII[im]
                 << "," << nr.nCIV[im] << "," << nr.xnCIV[im]
                 << "," << nr.nCV[im] << "," << nr.xnCV[im]
                 << "," << PRFe_id[im]
                 << "," << PRFHi_id[im]
                 << "," << PRFH2i_id[im]
                 << "," << PRFH3i_id[im]
                 << "," << PRFHeII_id[im]
                 << "," << PRFHeIII_id[im];
        // if (bnefix) {
        //     *outFile << scientific << setprecision(6)
        //              << "       " << PIerrorV
        //              << "    " << PIerrorD
        //              << "    " << PIerrorP
        //              << "       " << Vfsave
        //              << "    " << Dfsave
        //              << "    " << pecabs;
        // }
        // if (bkipt) {
        //     *outFile << scientific << setprecision(6)
        //              << "    " << PRFe_id[im] << " " << PRFHi_id[im] << " " << PRFH2i_id[im] << " " << PRFH3i_id[im] << " " << PRFHeII_id[im] << " " << PRFHeIII_id[im];
        // }
        *outFile << scientific << setprecision(6)
                 // << "    " << dtnew << "    " << omp_get_wtime()-tstartcalculation << "    " << minstopcrit << "    " << dtRF << endl;
                 << "," << dtnew << endl;
    }
}
