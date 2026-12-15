#include <algorithm>
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <limits>

#include <TH1D.h>
#include <TFile.h>
#include <TPaveStats.h>
#include <TCanvas.h>
#include <TStyle.h>

// Modified copy of v4/injectS-curve_test/threshold_minmax.C: reads threshold_map_values.csv (col,row first,
// output of drawmap.C); all outputs go to outDir.
// Usage: root -l -b -q 'threshold_minmax.C("test_output/threshold_map_values.csv", "test_output")'
void threshold_minmax(const char* inputFile = "threshold_map_values.csv", const char* outDir = ".")
{
    const std::string out = outDir;
    std::ifstream fin(inputFile);

    if (!fin) {
        std::cerr << "Cannot open " << inputFile << std::endl;
        return;
    }

    std::string line;
    std::getline(fin, line);  // skip header

    double minThreshold = std::numeric_limits<double>::max();
    double maxThreshold = std::numeric_limits<double>::lowest();

    double sumThreshold = 0.0;
    int nPixels = 0;

    int minRow = -1, minCol = -1;
    int maxRow = -1, maxCol = -1;

    // Histogram
    TH1D* hThreshold = new TH1D(
        "hThreshold",
        ";Per-pixel Optimized Threshold [keV];Number of Pixels",
        50, 0, 10
    );

    while (std::getline(fin, line))
    {
        if (line.empty()) continue;

        std::replace(line.begin(), line.end(), ',', ' '); // CSV -> whitespace
        std::istringstream ss(line);

        int row, col;
        double pedestal_mV;
        double dQdThr;
        double enc;
        double pedestalThreshold_e;
        double threeENC_e;
        double threshold_e;
        double threshold_keV;

        if (!(ss >> col
                 >> row
                 >> pedestal_mV
                 >> dQdThr
                 >> enc
                 >> pedestalThreshold_e
                 >> threeENC_e
                 >> threshold_e
                 >> threshold_keV))
        {
            continue;
        }

        // Fill histogram
        hThreshold->Fill(threshold_keV);

        sumThreshold += threshold_keV;
        nPixels++;

        if (threshold_keV < minThreshold) {
            minThreshold = threshold_keV;
            minRow = row;
            minCol = col;
        }

        if (threshold_keV > maxThreshold) {
            maxThreshold = threshold_keV;
            maxRow = row;
            maxCol = col;
        }
    }

    fin.close();

    if (nPixels == 0) {
        std::cout << "No valid pixels found." << std::endl;
        return;
    }

    double meanThreshold = sumThreshold / nPixels;

    // ---------------------------------------------------------
    // Print results
    // ---------------------------------------------------------

    std::cout << "Number of pixels = "
              << nPixels << std::endl;

    std::cout << "Mean threshold = "
              << meanThreshold << " keV" << std::endl;

    std::cout << "Minimum threshold = "
              << minThreshold << " keV"
              << "  (c" << minCol << "r" << minRow << ")"
              << std::endl;

    std::cout << "Maximum threshold = "
              << maxThreshold << " keV"
              << "  (c" << maxCol << "r" << maxRow << ")"
              << std::endl;

    // ---------------------------------------------------------
    // Draw histogram
    // ---------------------------------------------------------

    gStyle->SetOptStat(1110);

    TCanvas* c = new TCanvas(
        "c",
        "Threshold Distribution",
        800,
        600
    );
    hThreshold->SetLineWidth(1);
    hThreshold->Draw("HIST");
	c->Modified(); c->Update();

	TPaveStats *st = (TPaveStats*)gPad->GetPrimitive("stats");
	if (st) {
	    st->SetX1NDC(0.70);
	    st->SetX2NDC(0.90);
	    st->SetY1NDC(0.70);
	    st->SetY2NDC(0.90);
	}

    c->SaveAs((out + "/threshold_distribution.png").c_str());
    c->SaveAs((out + "/threshold_distribution.pdf").c_str());

    // ---------------------------------------------------------
    // Save ROOT file
    // ---------------------------------------------------------

    TFile* fout = new TFile(
        (out + "/threshold_distribution.root").c_str(),
        "RECREATE"
    );

    hThreshold->Write();
    fout->Close();

    std::cout << "Created threshold_distribution.png" << std::endl;
    std::cout << "Created threshold_distribution.pdf" << std::endl;
    std::cout << "Created threshold_distribution.root" << std::endl;
}
