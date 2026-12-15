#include <TFile.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TColor.h>
#include <TPaletteAxis.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <set>
#include <utility>
#include <algorithm>

// Modified copy of v4/injectS-curve_test/drawmaskmap.C: reads enc_results.csv (col,row first);
// all outputs go to outDir.
// Usage: root -l -b -q 'drawmaskmap.C("test_output/enc_results.csv", "test_output")'
void drawmaskmap(
    const char* inputFile = "enc_results.csv",
    const char* outDir = ".")
{
    const std::string out = outDir;
    const std::string outputRootS = out + "/masked_pixel_map.root";
    const char* outputRoot = outputRootS.c_str();
    std::ifstream input(inputFile);

    if (!input.is_open()) {
        std::cerr << "Error: cannot open "
                  << inputFile << std::endl;
        return;
    }

    // pair<Col, Row>
    std::set<std::pair<int, int>> validPixels;

    std::string line;

    int maxRow = -1;
    int maxCol = -1;

    while (std::getline(input, line)) {

        if (line.empty())
            continue;

        // Skip header and comment lines
        if (line.find("col") != std::string::npos ||
            line[0] == '#') {
            continue;
        }

    std::replace(line.begin(), line.end(), ',', ' '); // CSV -> whitespace
        std::istringstream ss(line);

        int row, col;

        double signalT50;
        double signalT50Err;
        double pedestal;
        double pedestalErr;
        double noiseSigma;
        double noiseSigmaErr;
        double deltaThr;
        double deltaThrErr;
        double dQdThr;
        double dQdThrErr;
        double enc;
        double encErr;

        if (!(ss >> col
                 >> row
                 >> signalT50
                 >> signalT50Err
                 >> pedestal
                 >> pedestalErr
                 >> noiseSigma
                 >> noiseSigmaErr
                 >> deltaThr
                 >> deltaThrErr
                 >> dQdThr
                 >> dQdThrErr
                 >> enc
                 >> encErr)) {
            continue;
        }

        validPixels.insert({col, row});

        maxRow = std::max(maxRow, row);
        maxCol = std::max(maxCol, col);
    }

    input.close();

    if (validPixels.empty()) {
        std::cerr << "Error: no valid pixel data found."
                  << std::endl;
        return;
    }

    std::cout << "Valid pixels: "
              << validPixels.size() << std::endl;

    std::cout << "Column range: 0 - "
              << maxCol << std::endl;

    std::cout << "Row range: 0 - "
              << maxRow << std::endl;

    TH2D* hMaskMap = new TH2D(
        "hMaskMap",
        ";Column;Row",
        //maxCol + 1, -0.5, maxCol + 0.5,
        //maxRow + 1, -0.5, maxRow + 0.5
        16,0,16,
        13,0,13
    );

    int numberOfMaskedPixels = 0;

    /*
      Bin value:
        0 = valid pixel
        1 = missing/masked pixel
    */

    for (int row = 0; row <= maxRow; ++row) {
        for (int col = 0; col <= maxCol; ++col) {

            const bool pixelExists =
                validPixels.count({col, row}) > 0;

            const int bin =
                hMaskMap->FindBin(col, row);

            if (pixelExists) {
                hMaskMap->SetBinContent(bin, 0.0);
            }
            else {
                hMaskMap->SetBinContent(bin, 1.0);
                ++numberOfMaskedPixels;
            }
        }
    }

    std::cout << "Missing/masked pixels: "
              << numberOfMaskedPixels << std::endl;

    // White for valid pixels, black for missing pixels
    gStyle->SetOptStat(0);

    TCanvas* cMaskMap = new TCanvas(
        "cMaskMap",
        "Masked Pixel Map",
        1000,
        800
    );

    cMaskMap->SetLeftMargin(0.11);
    cMaskMap->SetRightMargin(0.05);
    cMaskMap->SetBottomMargin(0.11);
    cMaskMap->SetTopMargin(0.06);

    hMaskMap->SetMinimum(0.0);
    hMaskMap->SetMaximum(1.0);

    hMaskMap->GetXaxis()->CenterTitle();
    hMaskMap->GetYaxis()->CenterTitle();

    hMaskMap->GetXaxis()->SetTitleSize(0.045);
    hMaskMap->GetYaxis()->SetTitleSize(0.045);

    hMaskMap->GetXaxis()->SetLabelSize(0.040);
    hMaskMap->GetYaxis()->SetLabelSize(0.040);

    // COL: no color bar
	hMaskMap->SetLineColor(kGray+2);
	hMaskMap->SetLineWidth(1);
	hMaskMap->SetFillColor(kBlack);
    hMaskMap->Draw("COL");
    hMaskMap->Draw("BOX same");
	
	cMaskMap->SetGrid();
    cMaskMap->SaveAs((out + "/masked_pixel_map.png").c_str());
    cMaskMap->SaveAs((out + "/masked_pixel_map.pdf").c_str());

    TFile* output = new TFile(
        outputRoot,
        "RECREATE"
    );

    hMaskMap->Write();
    cMaskMap->Write();

    output->Close();

    std::cout << "\nSaved files:" << std::endl;
    std::cout << "  masked_pixel_map.png" << std::endl;
    std::cout << "  masked_pixel_map.pdf" << std::endl;
    std::cout << "  " << outputRoot << std::endl;
}
