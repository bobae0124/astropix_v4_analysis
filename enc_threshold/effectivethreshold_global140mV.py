# Modified copy of v4/injectS-curve_test/effectivethreshold_global140mV.py:
# reads enc_results.csv (col,row first); outputs go to outdir.
# Usage: python3 effectivethreshold_global140mV.py test_output/enc_results.csv test_output
import ROOT,math,sys,os

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(1110)

infile=sys.argv[1] if len(sys.argv)>1 else "enc_results.csv"
outdir=sys.argv[2] if len(sys.argv)>2 else "."
outfile=os.path.join(outdir,"effective_threshold_140mV.root")

global_thr=140.0
eV_per_e=3.62

vals=[]

with open(infile) as f:
    f.readline()   # header
    for line in f:
        if not line.strip(): continue
        t=line.strip().split(",")
        if len(t)<14: continue

        col=int(t[0]); row=int(t[1])
        pedestal=float(t[4]); pedestal_err=float(t[5])
        dq=float(t[10]); dq_err=float(t[11])

        dthr=global_thr-pedestal
        qthr=dthr*dq
        ethr=qthr*eV_per_e/1000.0

        # uncertainty
        qerr=math.sqrt((dq*pedestal_err)**2+(dthr*dq_err)**2)
        eerr=qerr*eV_per_e/1000.0

        vals.append((row,col,ethr,eerr,pedestal,dq))

print(f"Pixels = {len(vals)}")

# ============================================================
# ROOT objects
# ============================================================
fout=ROOT.TFile(outfile,"RECREATE")

hmap=ROOT.TH2F(
    "h_effective_threshold_map",
    ";Column;Row;Effective Threshold [keV]",
    16,0,16,
    13,0,13
)

hthr=ROOT.TH1F(
    "h_effective_threshold",
    ";Effective Threshold [keV];Number of Pixels",
    60,0,30
)

for row,col,e,eerr,ped,dq in vals:
    hmap.SetBinContent(col+1,row+1,e)
    hthr.Fill(e)

# ============================================================
# MAP
# ============================================================
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetPaintTextFormat(".1f")

c1=ROOT.TCanvas("c_map","",800,600)
c1.SetLeftMargin(0.10)
c1.SetRightMargin(0.15)
c1.SetBottomMargin(0.11)

hmap.SetMinimum(0)
hmap.Draw("COLZ TEXT")

c1.Update()

c1.SaveAs(os.path.join(outdir,"effective_threshold_map_140mV.png"))
c1.SaveAs(os.path.join(outdir,"effective_threshold_map_140mV.pdf"))
# ============================================================
# HISTOGRAM
# ============================================================
ROOT.gStyle.SetOptStat(1110)

c2=ROOT.TCanvas("c_hist","",800,600)
c2.SetLeftMargin(0.1)
c2.SetRightMargin(0.1)
c2.SetBottomMargin(0.12)

hthr.SetLineWidth(1)
hthr.Draw("HIST")

c2.Update()

st=ROOT.gPad.GetPrimitive("stats")

if st:
    st.SetX1NDC(0.70)
    st.SetX2NDC(0.90)
    st.SetY1NDC(0.70)
    st.SetY2NDC(0.90)

c2.Modified()
c2.Update()

#ymin=ROOT.gPad.GetUymin()
#ymax=ROOT.gPad.GetUymax()
#
## Bottom of stat box = 0.70 in NDC
#yline_max=ymin+0.70*(ymax-ymin)
#
#line25=ROOT.TLine(25.0,ymin,25.0,yline_max)
#line25.SetLineStyle(2)
#line25.SetLineWidth(2)
#line25.Draw("SAME")
#
#text25=ROOT.TLatex()
#text25.SetTextSize(0.030)
#text25.SetTextAlign(31)
#text25.DrawLatex(
#    24.5,
#    yline_max*0.95,
#    "Target AstroPix dynamic range lower bound: 25 keV"
#)
#
#c2.Modified()
#c2.Update()

c2.SaveAs(os.path.join(outdir,"effective_threshold_hist_140mV.png"))
c2.SaveAs(os.path.join(outdir,"effective_threshold_hist_140mV.pdf"))
#
#c1=ROOT.TCanvas("c_map","",900,650)
#c1.SetLeftMargin(0.10)
#c1.SetRightMargin(0.16)
#c1.SetBottomMargin(0.11)
#
#ROOT.gStyle.SetPaintTextFormat(".1f")
#
#hmap.SetMinimum(0)
#hmap.Draw("COLZ TEXT")
#
#c1.SaveAs("effective_threshold_map_140mV.png")
#c1.SaveAs("effective_threshold_map_140mV.pdf")

# ============================================================
# HISTOGRAM
# ============================================================
#c2=ROOT.TCanvas("c_hist","",800,600)
#c2.SetLeftMargin(0.13)
#c2.SetBottomMargin(0.12)
#
#hthr.SetLineWidth(2)
#hthr.Draw("HIST")
#
#mean=hthr.GetMean()
#rms=hthr.GetRMS()
#
#print(f"Mean threshold = {mean:.3f} keV")
#print(f"RMS            = {rms:.3f} keV")
#print(f"Min            = {min(v[2] for v in vals):.3f} keV")
#print(f"Max            = {max(v[2] for v in vals):.3f} keV")
#
#c2.SaveAs("effective_threshold_hist_140mV.png")
#c2.SaveAs("effective_threshold_hist_140mV.pdf")

# ============================================================
# Save ROOT
# ============================================================
fout.cd()
hmap.Write()
hthr.Write()
c1.Write()
c2.Write()
fout.Close()

print(f"Saved: {outfile}")
