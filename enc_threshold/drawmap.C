#include <TFile.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TStyle.h>
#include <TLatex.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
#include <iomanip>

struct PixelData {
    int row;
    int col;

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

    double thresholdElectrons;
};

// Modified copy of v4/injectS-curve_test/drawmap.C: reads enc_results.csv (col,row first),
// writes threshold_map_values.csv (col,row first); all outputs go to outDir.
// Usage: root -l -b -q 'drawmap.C("test_output/enc_results.csv", "test_output")'
void drawmap(
    const char* inputFile = "enc_results.csv",
    const char* outDir = ".")
{
    const std::string out = outDir;
    const std::string outputRootS = out + "/noise_threshold_maps.root";
    const char* outputRoot = outputRootS.c_str();
    std::ifstream input(inputFile);

    if (!input.is_open()) {
        std::cerr << "Error: cannot open " << inputFile << std::endl;
        return;
    }

    std::vector<PixelData> pixels;

    std::string line;
    int maxRow = -1;
    int maxCol = -1;

    while (std::getline(input, line)) {

        if (line.empty())
            continue;

        // Skip the header or comment lines
        if (line.find("col") != std::string::npos ||
            line[0] == '#') {
            continue;
        }

    std::replace(line.begin(), line.end(), ',', ' '); // CSV -> whitespace
        std::istringstream ss(line);

        PixelData p;

        if (!(ss >> p.col
                 >> p.row
                 >> p.signalT50
                 >> p.signalT50Err
                 >> p.pedestal
                 >> p.pedestalErr
                 >> p.noiseSigma
                 >> p.noiseSigmaErr
                 >> p.deltaThr
                 >> p.deltaThrErr
                 >> p.dQdThr
                 >> p.dQdThrErr
                 >> p.enc
                 >> p.encErr)) {
            continue;
        }

        // Threshold = pedestal converted to electrons + 3 × ENC
        //p.thresholdElectrons = 3.0 * p.enc;
        p.thresholdElectrons = 5.0 * p.enc;

        pixels.push_back(p);

        maxRow = std::max(maxRow, p.row);
        maxCol = std::max(maxCol, p.col);
    }

    input.close();

    if (pixels.empty()) {
        std::cerr << "Error: no valid pixel data found." << std::endl;
        return;
    }

    std::cout << "Read " << pixels.size() << " pixels" << std::endl;
    std::cout << "Column range: 0 - " << maxCol << std::endl;
    std::cout << "Row range:    0 - " << maxRow << std::endl;

    TH2D* hNoiseMap = new TH2D(
        "hNoiseMap",
        ";Column;Row;ENC [e^{-}]",
        //";Column;Row;Noise in electrons [e^{-}]",
		16,0,16,13,0,13
    );

    TH2D* hThresholdMap = new TH2D(
        "hThresholdMap",
        ";Column;Row;Threshold [e^{-}]",
		16,0,16,13,0,13
    );
	hThresholdMap->GetZaxis()->SetTitleOffset(1.4);

	TH2D* hThresholdEnergyMap = new TH2D(
	    "hThresholdEnergyMap",
	    ";Column;Row;Optimized Threshold [keV]",
		16,0,16,13,0,13
	);
    // Optional uncertainty maps
    TH2D* hNoiseErrorMap = new TH2D(
        "hNoiseErrorMap",
        "ENC Uncertainty Map;Column;Row;ENC uncertainty [e^{-}]",
		16,0,16,13,0,13
    );
	
	TH1D *hThreshold = new TH1D(
    "hThreshold",
    ";Threshold [e^{-}];Number of Pixels",
    50, 0, 5000);

	TH1D *hThresholdEnergy = new TH1D(
	    "hThresholdEnergy",
	    ";Threshold [keV];Number of Pixels",
	    50, 0, 20);
    for (const auto& p : pixels) {
        hNoiseMap->SetBinContent(
            hNoiseMap->FindBin(p.col, p.row),
            p.enc
        );

        hNoiseMap->SetBinError(
            hNoiseMap->FindBin(p.col, p.row),
            p.encErr
        );

        hNoiseErrorMap->SetBinContent(
            hNoiseErrorMap->FindBin(p.col, p.row),
            p.encErr
        );

        hThresholdMap->SetBinContent(
            hThresholdMap->FindBin(p.col, p.row),
            p.thresholdElectrons
        );

		const double threshold_keV = p.thresholdElectrons * 3.6 / 1000.0;
		
		hThresholdEnergyMap->SetBinContent(
		    hThresholdEnergyMap->FindBin(p.col, p.row),
		    threshold_keV
		);
		hThreshold->Fill(p.thresholdElectrons);
		hThresholdEnergy->Fill(threshold_keV);

    }

    // Save calculated threshold values
    std::ofstream thresholdOutput(out + "/threshold_map_values.csv");

    thresholdOutput
        << "col,row,pedestal_mV,dqdthr_e_per_mV,enc_e,"
        << "pedestal_threshold_e,three_enc_e,threshold_e,threshold_keV\n";

    thresholdOutput << std::fixed << std::setprecision(6);

    for (const auto& p : pixels) {
        const double pedestalThreshold =
            p.pedestal * p.dQdThr;

        const double threeENC =
            3.0 * p.enc;

        thresholdOutput
            << p.col << ","
            << p.row << ","
            << p.pedestal << ","
            << p.dQdThr << ","
            << p.enc << ","
            << pedestalThreshold << ","
            << threeENC << ","
			<< p.thresholdElectrons << ","
			<< p.thresholdElectrons * 3.6 / 1000.0 << "\n";
    }

    thresholdOutput.close();

    gStyle->SetOptStat(0);
    gStyle->SetNumberContours(100);
    gStyle->SetPaintTextFormat(".0f");

    // Noise map
    TCanvas* cNoise = new TCanvas(
        "cNoise",
        "Noise Map",
        1000,
        800
    );

    cNoise->SetRightMargin(0.16);
    cNoise->SetLeftMargin(0.10);
    cNoise->SetBottomMargin(0.10);

    hNoiseMap->SetMinimum(0);
    hNoiseMap->Draw("COLZ");

    cNoise->SaveAs((out + "/noise_map.png").c_str());
    cNoise->SaveAs((out + "/noise_map.pdf").c_str());

    // Noise map with values printed in each pixel
    TCanvas* cNoiseText = new TCanvas(
        "cNoiseText",
        "Noise Map with Values",
        800,600    );

    cNoiseText->SetRightMargin(0.16);
    cNoiseText->SetLeftMargin(0.10);
    cNoiseText->SetBottomMargin(0.10);
	hNoiseMap->GetZaxis()->SetTitleOffset(1.4);
    hNoiseMap->Draw("COLZ TEXT");

    cNoiseText->SaveAs((out + "/noise_map_with_values.png").c_str());
    cNoiseText->SaveAs((out + "/noise_map_with_values.pdf").c_str());

    // Threshold map
    TCanvas* cThreshold = new TCanvas(
        "cThreshold",
        "Threshold Map",
        800,600
    );

    cThreshold->SetRightMargin(0.16);
    cThreshold->SetLeftMargin(0.10);
    cThreshold->SetBottomMargin(0.10);

    hThresholdMap->SetMinimum(0);
    hThresholdMap->Draw("COLZ");

    cThreshold->SaveAs((out + "/threshold_map.png").c_str());
    cThreshold->SaveAs((out + "/threshold_map.pdf").c_str());

    // Threshold map with values printed in each pixel
    TCanvas* cThresholdText = new TCanvas(
        "cThresholdText",
        "Threshold Map with Values",
        1200,
        900
    );

    cThresholdText->SetRightMargin(0.16);
    cThresholdText->SetLeftMargin(0.10);
    cThresholdText->SetBottomMargin(0.10);

    hThresholdMap->Draw("COLZ TEXT");

    cThresholdText->SaveAs((out + "/threshold_map_with_values.png").c_str());
    cThresholdText->SaveAs((out + "/threshold_map_with_values.pdf").c_str());


	TCanvas *cThresholdEnergy = new TCanvas(
	    "cThresholdEnergy",
	    "Threshold Energy Map",
	    800, 600);
	
	cThresholdEnergy->SetRightMargin(0.16);
	hThresholdEnergyMap->GetZaxis()->SetTitleOffset(1.3);
	hThresholdEnergyMap->Draw("COLZ TEXT");
	gStyle->SetPaintTextFormat(".1f");
	
	cThresholdEnergy->SaveAs((out + "/threshold_energy_map.png").c_str());
	cThresholdEnergy->SaveAs((out + "/threshold_energy_map.pdf").c_str());


	TCanvas *cThresholdHist = new TCanvas(
    "cThresholdHist",
    "Threshold Histogram",
    800,600);

	hThreshold->SetLineWidth(1);
	hThreshold->Draw("HIST");
	
	cThresholdHist->SaveAs((out + "/threshold_histogram.png").c_str());
	cThresholdHist->SaveAs((out + "/threshold_histogram.pdf").c_str());

	TCanvas *cThresholdEnergyHist = new TCanvas(
	    "cThresholdEnergyHist",
	    "Threshold Energy Histogram",
	    800,600);
	
	hThresholdEnergy->SetLineWidth(1);
	hThresholdEnergy->Draw("HIST");
	
	cThresholdEnergyHist->SaveAs((out + "/threshold_energy_histogram.png").c_str());
	cThresholdEnergyHist->SaveAs((out + "/threshold_energy_histogram.pdf").c_str());




    // Save ROOT objects
    TFile* output = new TFile(outputRoot, "RECREATE");

    hNoiseMap->Write();
    hNoiseErrorMap->Write();
    hThresholdMap->Write();
	hThreshold->Write();
	hThresholdEnergy->Write();
	
	cThresholdHist->Write();
	cThresholdEnergyHist->Write();


    cNoise->Write();
    cNoiseText->Write();
    cThreshold->Write();
    cThresholdText->Write();
	hThresholdEnergyMap->Write();
	cThresholdEnergy->Write();
    output->Close();

    std::cout << "\nOutput files:" << std::endl;
    std::cout << "  " << outputRoot << std::endl;
    std::cout << "  noise_map.png/pdf" << std::endl;
    std::cout << "  noise_map_with_values.png/pdf" << std::endl;
    std::cout << "  threshold_map.png/pdf" << std::endl;
    std::cout << "  threshold_map_with_values.png/pdf" << std::endl;
    std::cout << "  threshold_map_values.csv" << std::endl;
}
