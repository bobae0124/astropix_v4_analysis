// csv_to_root.C : AstroPix v4 source run CSV -> ntuple + per-pixel ToT histograms, in ONE pass over each CSV.
//
// Based on v4/bench_sourceTest/convert_csv_to_ntuple_woHittime.C (CSV -> tree "astrov4")
//      and v4/analysis/astrov4.C + ExampleXROOTD.C (tree -> h_totus_cXrY histograms).
//
// For every CSV in the list:
//   <outDir>/ntuple/<run>.root        tree "astrov4": one entry per readout (dec_order==0 starts a new one),
//                                     branches as before: event, chipID, payload, row, col, ts1, tsfine1, ts2, tsfine2,
//                                     tsneg1, tsneg2, tstdc1, tstdc2, ts_dec1, ts_dec2, tot_us
//   <outDir>/histo/histo_<run>.root   h_hitmap (col x row), h_hitcol, h_hitrow, h_totus_cXrY
// and, if mergedName is given, the sum of all histo files of the list:
//   <outDir>/histo/<mergedName>
//
// Histogram cuts (same as astrov4.C, range fixed): chipID==0, payload==7, 0<=col<16, 0<=row<13.
// The ntuple keeps ALL hits (no cut), like the original converter.
//
// ToT binning: 2000 bins, 0-500 us = 0.25 us per bin (smallest binning).
//   Rebin(2) -> 0.5 us (= binning of the Feb Am/Ba fits, identical bin edges).
//   ToT is quantized in 0.05 us steps; bin edges at multiples of 0.25 us are exact in float,
//   so every 0.25 us bin contains exactly 5 possible ToT values (no binning artifacts).
//
// Fixed w.r.t. the original converter: no empty first entry, last readout is written,
// a line that cannot be parsed is reported (with its line number) instead of stopping silently.
// A 17th column (hittime, older CSV format) is accepted and ignored.
//
// Usage (compile with +):
//   root -l -b -q 'csv_to_root.C+("list_am241.txt", "/path/to/v4/bench_sourceTest", "output", "histo_am241_merged.root")'
//   writeNtuple=false (5th argument) writes only the histograms.
#include <TFile.h>
#include <TObjArray.h>
#include <TTree.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TString.h>
#include <TSystem.h>
#include <TFileMerger.h>
#include <TStopwatch.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace cfg {
   const int    kNCol = 16, kNRow = 13;
   const int    kTotBins = 2000;             // 0.25 us bins
   const double kTotMin = 0., kTotMax = 500.;
   const int    kChipID = 0, kPayload = 7;
}

// ---------------------------------------------------------------- one CSV
static bool ConvertOne(const TString &csvPath, const TString &ntupleFile,
                       const TString &histoFile, bool writeNtuple)
{
   using namespace cfg;
   FILE *fp = fopen(csvPath, "r");
   if (!fp) { std::cout << "  ERROR: cannot open " << csvPath << std::endl; return false; }

   // header: count columns (16 = current format, 17 = with hittime)
   char *line = nullptr; size_t cap = 0;
   if (getline(&line, &cap, fp) <= 0) { std::cout << "  ERROR: empty file" << std::endl; fclose(fp); return false; }
   int nHeaderCols = 0;
   { TString h(line); h = h.Strip(TString::kBoth); TObjArray *t = h.Tokenize(" \t,"); nHeaderCols = t->GetEntries(); delete t; }
   if (nHeaderCols != 16 && nHeaderCols != 17)
      std::cout << "  WARNING: header has " << nHeaderCols << " columns (expected 16)" << std::endl;

   // ---- ntuple
   TFile *fN = nullptr; TTree *tree = nullptr;
   Int_t event = 0;
   std::vector<Int_t> vchipID, vpayload, vrow, vcol, vts1, vtsfine1, vts2, vtsfine2, vtsneg1, vtsneg2,
                      vtstdc1, vtstdc2, vts_dec1, vts_dec2;
   std::vector<Float_t> vtot_us;
   if (writeNtuple) {
      fN = new TFile(ntupleFile, "RECREATE");
      tree = new TTree("astrov4", "data from csv file");
      tree->Branch("event",   &event);
      tree->Branch("chipID",  &vchipID);
      tree->Branch("payload", &vpayload);
      tree->Branch("row",     &vrow);
      tree->Branch("col",     &vcol);
      tree->Branch("ts1",     &vts1);
      tree->Branch("tsfine1", &vtsfine1);
      tree->Branch("ts2",     &vts2);
      tree->Branch("tsfine2", &vtsfine2);
      tree->Branch("tsneg1",  &vtsneg1);
      tree->Branch("tsneg2",  &vtsneg2);
      tree->Branch("tstdc1",  &vtstdc1);
      tree->Branch("tstdc2",  &vtstdc2);
      tree->Branch("ts_dec1", &vts_dec1);
      tree->Branch("ts_dec2", &vts_dec2);
      tree->Branch("tot_us",  &vtot_us);
   }
   auto fillAndClear = [&]() {
      if (!writeNtuple || vchipID.empty()) return;
      tree->Fill();
      ++event;
      vchipID.clear(); vpayload.clear(); vrow.clear(); vcol.clear();
      vts1.clear(); vtsfine1.clear(); vts2.clear(); vtsfine2.clear();
      vtsneg1.clear(); vtsneg2.clear(); vtstdc1.clear(); vtstdc2.clear();
      vts_dec1.clear(); vts_dec2.clear(); vtot_us.clear();
   };

   // ---- histograms (not attached to any file until written)
   TH1::AddDirectory(kFALSE);
   TH2D *h_hitmap = new TH2D("h_hitmap", "hit map;Column;Row", kNCol, 0, kNCol, kNRow, 0, kNRow);
   TH1D *h_hitcol = new TH1D("h_hitcol", "column hit map;Column;Hits", kNCol, 0, kNCol);
   TH1D *h_hitrow = new TH1D("h_hitrow", "row hit map;Row;Hits", kNRow, 0, kNRow);
   std::vector<TH1D*> h_totus(kNCol * kNRow);
   for (int c = 0; c < kNCol; c++)
      for (int r = 0; r < kNRow; r++)
         h_totus[c*kNRow + r] = new TH1D(Form("h_totus_c%dr%d", c, r), Form("c%dr%d;ToT [#mus];Counts / 0.25 #mus", c, r),
                                         kTotBins, kTotMin, kTotMax);

   // ---- read
   Long64_t nLine = 1, nHit = 0, nBad = 0, nChip = 0, nPay = 0, nRange = 0, nFill = 0;
   long v[17];
   while (getline(&line, &cap, fp) > 0) {
      ++nLine;
      char *p = line, *end = nullptr;
      // skip empty lines
      while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n') ++p;
      if (*p == '\0') continue;
      p = line;
      bool ok = true;
      for (int k = 0; k < 15; k++) {                       // 15 integer columns
         v[k] = strtol(p, &end, 10);
         if (end == p) { ok = false; break; }
         p = end; while (*p == ',' ) ++p;
      }
      float tot = 0.f;
      if (ok) { tot = strtof(p, &end); if (end == p) ok = false; }
      if (!ok) {
         if (++nBad <= 5) std::cout << "  WARNING: cannot parse line " << nLine << " -> skipped" << std::endl;
         continue;
      }
      const int ord = v[0], cID = v[1], pay = v[2], row = v[3], col = v[4];

      if (writeNtuple) {
         if (ord == 0) fillAndClear();                     // dec_order 0 = first hit of a new readout
         vchipID.push_back(cID);   vpayload.push_back(pay);
         vrow.push_back(row);      vcol.push_back(col);
         vts1.push_back(v[5]);     vtsfine1.push_back(v[6]);
         vts2.push_back(v[7]);     vtsfine2.push_back(v[8]);
         vtsneg1.push_back(v[9]);  vtsneg2.push_back(v[10]);
         vtstdc1.push_back(v[11]); vtstdc2.push_back(v[12]);
         vts_dec1.push_back(v[13]); vts_dec2.push_back(v[14]);
         vtot_us.push_back(tot);
      }
      ++nHit;
      if (cID != kChipID)  { ++nChip; continue; }
      if (pay != kPayload) { ++nPay;  continue; }
      if (col < 0 || col >= kNCol || row < 0 || row >= kNRow) { ++nRange; continue; }
      h_hitmap->Fill(col, row);
      h_hitcol->Fill(col);
      h_hitrow->Fill(row);
      h_totus[col*kNRow + row]->Fill(tot);
      ++nFill;
   }
   free(line);
   fclose(fp);

   if (writeNtuple) {
      fillAndClear();                                      // last readout
      fN->cd();
      tree->Write();
      std::cout << "  ntuple: " << tree->GetEntries() << " readouts -> " << ntupleFile << std::endl;
      fN->Close(); delete fN;
   }

   TFile fH(histoFile, "RECREATE");
   h_hitmap->Write(); h_hitcol->Write(); h_hitrow->Write();
   for (auto *h : h_totus) h->Write();
   fH.Close();
   delete h_hitmap; delete h_hitcol; delete h_hitrow;
   for (auto *h : h_totus) delete h;

   std::cout << "  hits " << nHit << " | in histograms " << nFill
             << " | removed: chipID!=0 " << nChip << ", payload!=7 " << nPay << ", col/row out of range " << nRange;
   if (nBad) std::cout << " | unparsable lines " << nBad;
   std::cout << "\n  histo: " << histoFile << std::endl;
   return true;
}

// ---------------------------------------------------------------- main
int csv_to_root(const char *listFile, const char *csvDir = ".", const char *outDir = "output",
                const char *mergedName = "", bool writeNtuple = true)
{
   std::ifstream in(listFile);
   if (!in.is_open()) { std::cout << "cannot open list " << listFile << std::endl; return 1; }
   std::vector<TString> runs;
   std::string s;
   while (std::getline(in, s)) {
      TString t(s.c_str()); t = t.Strip(TString::kBoth);
      if (t.IsNull() || t.BeginsWith("#")) continue;
      t = gSystem->BaseName(t);
      if (t.EndsWith(".csv"))  t.Remove(t.Length() - 4);
      if (t.EndsWith(".root")) t.Remove(t.Length() - 5);
      runs.push_back(t);
   }
   TString nDir = Form("%s/ntuple", outDir), hDir = Form("%s/histo", outDir);
   if (writeNtuple) gSystem->mkdir(nDir, kTRUE);
   gSystem->mkdir(hDir, kTRUE);
   std::cout << runs.size() << " runs in " << listFile << std::endl;

   std::vector<TString> histoFiles;
   TStopwatch sw;
   for (size_t i = 0; i < runs.size(); i++) {
      TString csv = Form("%s/%s.csv", csvDir, runs[i].Data());
      std::cout << ">>> " << i + 1 << "/" << runs.size() << " " << runs[i] << std::endl;
      if (gSystem->AccessPathName(csv)) { std::cout << "  WARNING: missing " << csv << " -> skipped" << std::endl; continue; }
      TString hf = Form("%s/histo_%s.root", hDir.Data(), runs[i].Data());
      if (ConvertOne(csv, Form("%s/%s.root", nDir.Data(), runs[i].Data()), hf, writeNtuple))
         histoFiles.push_back(hf);
   }

   if (mergedName && *mergedName && !histoFiles.empty()) {
      TString merged = Form("%s/%s", hDir.Data(), mergedName);
      TFileMerger m(kFALSE);
      m.SetPrintLevel(0);
      m.OutputFile(merged, "RECREATE");
      for (auto &f : histoFiles) m.AddFile(f, kFALSE);
      if (m.Merge()) std::cout << "merged " << histoFiles.size() << " runs -> " << merged << std::endl;
      else           std::cout << "ERROR: merging failed" << std::endl;
   }
   std::cout << "done (" << Form("%.0f", sw.RealTime()) << " s)" << std::endl;
   return 0;
}
