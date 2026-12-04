// PMT39 single-photoelectron charge from the laser calibration run (Gaussian peak fit -> spe_charge_fit.pdf, Q_SPE = 1.592 pC)
// and a per-sample N_pe summary of the light-yield files (npe_summary.csv). Run: root -l -b -q npe.C
double quant(TH1*h,double q){double x;h->GetQuantiles(1,&x,&q);return x;}
void npe(){
 gStyle->SetOptStat(0);
 TFile*F=TFile::Open("pmt39_roots/NEW_PMT39_gain_scan29july26_PMT39_gain_scan_1700_LED_7p2.root");
 TH1D*h=(TH1D*)F->Get("PulseCharge"); h->SetDirectory(0);
 TH1*r=(TH1*)h->Clone("r"); r->Rebin(4);
 r->GetXaxis()->SetRangeUser(0.3,20); double pk=r->GetBinCenter(r->GetMaximumBin());
 TF1*g=new TF1("g","gaus",pk-0.45,pk+0.45); r->Fit(g,"QRL0");
 TF1*p=new TF1("p","[0]*exp([2]*log(x/[1])-(1+[2])*(x/[1]-1))",0.85*pk,8);
 p->SetParameters(r->GetMaximum()*1.2,1.6,6); p->SetParLimits(1,0.5,4); p->SetParLimits(2,0,100); r->Fit(p,"QRL0");
 double qG=g->GetParameter(1), qP=p->GetParameter(1);
 printf("SPE (1700 V, LED): entries %.0f  hist mean %.3f  median %.3f  Gauss peak %.3f+-%.3f (sigma %.3f, chi2/ndf %.2f)  Polya mean %.3f+-%.3f theta %.1f chi2/ndf %.2f\n",
  h->GetEntries(),h->GetMean(),quant(h,0.5),qG,g->GetParError(1),g->GetParameter(2),g->GetChisquare()/g->GetNDF(),qP,p->GetParError(1),p->GetParameter(2),p->GetChisquare()/p->GetNDF());
 const double ATT=pow(10,10./20); double qspe=qG;
 printf("attenuator factor %.4f, SPE used %.3f pC\n",ATT,qspe);
 const char* fs[4]={"SH_Project_Sem1_26_Nov_27_PMT39_water_10dB.root","SH_Project_Sem1_26_Nov_28_PMT39_4MU_30ppm_10dB.root","SH_Project_Sem1_26_Nov_28_PMT39_4MU_100ppm_10dB.root","SH_Project_Sem1_26_Nov_29_PMT39_4MU_600ppm_10dB.root"};
 const char* lab[4]={"water","4MU 30 ppm","4MU 100 ppm","4MU 600 ppm"};
 FILE*csv=fopen("npe_summary.csv","w");
 fprintf(csv,"sample,events,pulses,mean_charge_pC,mean_npe,median_npe,q10_npe,q90_npe,frac_height_ge_700mV\n");
 for(int k=0;k<4;k++){TFile*G=TFile::Open(Form("pmt39_roots/%s",fs[k])); TH1D*q=(TH1D*)G->Get("PulseCharge"); TH1D*ht=(TH1D*)G->Get("PulseHeight"); TH1D*b=(TH1D*)G->Get("Baseline");
  double sat=ht->Integral(ht->FindBin(700),ht->GetNbinsX()+1)/ht->GetEntries();
  double s=ATT/qspe;
  printf("%-12s events %6.0f pulses %6.0f | Q mean %6.2f median %6.2f pC | Npe mean %6.1f median %6.1f  10%%:%6.1f 90%%:%6.1f | height>=700mV %.1f%% | maxheight bin %.0f\n",
    lab[k],b->GetEntries(),q->GetEntries(),q->GetMean(),quant(q,.5),q->GetMean()*s,quant(q,.5)*s,quant(q,.1)*s,quant(q,.9)*s,100*sat,ht->GetBinLowEdge(ht->FindLastBinAbove(0)));
  fprintf(csv,"%s,%.0f,%.0f,%.3f,%.2f,%.2f,%.2f,%.2f,%.4f\n",lab[k],b->GetEntries(),q->GetEntries(),q->GetMean(),q->GetMean()*s,quant(q,.5)*s,quant(q,.1)*s,quant(q,.9)*s,sat);
  G->Close();}
 fclose(csv);
 TCanvas*c2=new TCanvas("c2","",900,650); r->GetXaxis()->SetRangeUser(0,6); r->SetTitle("PMT39 single-photoelectron charge (1700 V);Charge [pC];Entries"); r->Draw("hist"); g->SetLineColor(kBlue+1); g->SetLineStyle(2); g->Draw("same");
 TLegend*L2=new TLegend(0.5,0.78,0.88,0.88); L2->AddEntry(g,Form("SPE peak (Gauss fit) %.3f #pm %.3f pC",qG,g->GetParError(1)),"l"); L2->Draw();
 c2->SaveAs("spe_charge_fit.pdf");
}
