// N_pe spectra of the H1949 cosmic-muon runs with NO fits, zoomed out, to show how little is at high N_pe.
// Same conversion as h1949_npe.C: N_pe = Q x 1.995 / 10.97 pC (6 dB attenuator, -2400 V SPE charge).
// 0.5 pC bins kept (0.091 p.e./bin). Full histogram range is 0-1000 pC = 0-182 p.e.
// Run from this folder:  root -l -b -q h1949_npe_nofit.C
const char  *IN_ROOTS = "H1949_scintillation_roots/";
const char  *OUT      = "npe_nofit/";
const double ATT      = 1.99526, SPE_Q = 4.57*2.4;
const bool   NOV18_NO_ATT = false;               // true: Nov 18 taken without the attenuator
const double VIEW_HI[] = {182.0, 80.0, 50.0};    // zoomed-out views (p.e.): whole histogram, 0-80 and 0-50
const int    N_VIEW    = sizeof(VIEW_HI) / sizeof(VIEW_HI[0]);
const double LIN_YMAX[] = {0, 400, 0};            // per view: fixed y-axis top of the linear single-run plots (events); 0 = automatic
const double MARKS[3]   = {5, 10, 20};           // legend lists the number of pulses above these N_pe
const double LIN_FROM   = 0.5;                   // linear plots: y scale set by the data above this N_pe (the noise spike below it is cut off)

static void savePlot(TCanvas*c,TH1*h,const TString&path,bool logy,double ymax){
  c->SetLogy(logy); h->SetMinimum(logy?0.5:0); h->SetMaximum(ymax); c->Modified(); c->Update();
  c->SaveAs(path+".pdf"); TString d=gSystem->DirName(path+".pdf");
  gSystem->Exec(Form("qlmanage -t -s 1800 -o '%s' '%s.pdf' >/dev/null 2>&1; mv -f '%s.pdf.png' '%s.png'",d.Data(),path.Data(),path.Data(),path.Data()));
}
void h1949_npe_nofit(){
  gStyle->SetOptStat(0); gErrorIgnoreLevel=kWarning;
  const int NR=4;
  const char* files[NR]={"SH_Project_Sem1_26_Nov_18_water_muon_1","SH_Project_Sem1_26_Nov_19_1ppm_mu4_cosmic",
                         "SH_Project_Sem1_26_Nov_20_water_muon_2","SH_Project_Sem1_26_Nov_23_50ppm_mu4_cosmic"};
  const char* tag[NR]={"Nov18_water_1","Nov19_1ppm_4MU","Nov20_water_2","Nov23_50ppm_4MU"};
  const char* lab[NR]={"Nov 18, water 1","Nov 19, 1 ppm 4-MU","Nov 20, water 2","Nov 23, 50 ppm 4-MU"};
  const int col[NR]={kBlack,kBlue,kRed,kGreen+2};
  TCanvas*c=new TCanvas("c","",900,600);
  TH1D* hs[NR]; double trig[NR];
  for(int i=0;i<NR;i++){
    double X=((i==0&&NOV18_NO_ATT)?1.0:ATT)/SPE_Q;
    TFile*F=TFile::Open(Form("%s%s.root",IN_ROOTS,files[i]));
    TH1*q=(TH1*)F->Get("PulseCharge"); trig[i]=((TH1*)F->Get("Baseline"))->GetEntries();
    TH1D*h=new TH1D(Form("n%d",i),Form("Photoelectrons per muon, %s (H1949, %s);N_{pe};events",lab[i],(i==0&&NOV18_NO_ATT)?"no attenuator":"6 dB corrected"),
                    q->GetNbinsX(),0,q->GetXaxis()->GetXmax()*X);
    for(int b=0;b<=q->GetNbinsX()+1;b++){h->SetBinContent(b,q->GetBinContent(b));h->SetBinError(b,q->GetBinError(b));}
    h->SetEntries(q->GetEntries()); h->SetDirectory(0); h->SetLineColor(kBlue); hs[i]=h; F->Close();
    double N=h->GetEntries();
    for(int v=0;v<N_VIEW;v++){
      c->Clear(); c->cd(); h->GetXaxis()->SetRangeUser(0,VIEW_HI[v]); h->Draw("hist");
      TLegend*L=new TLegend(0.42,0.56,0.89,0.88); L->SetTextSize(0.03); L->SetBorderSize(1);
      L->AddEntry(h,Form("data (%.0f entries)",N),"l");
      L->AddEntry((TObject*)0,Form("%.0f triggers",trig[i]),"");
      for(double m:MARKS){ double n=h->Integral(h->FindBin(m),h->GetNbinsX()+1);
        L->AddEntry((TObject*)0,Form("N_{pe} > %g: %.0f pulses (%.2f%% of triggers)",m,n,100*n/trig[i]),""); }
      L->AddEntry((TObject*)0,Form("0.091 p.e. bins (0.5 pC); overflow %.0f",h->GetBinContent(h->GetNbinsX()+1)),"");
      L->AddEntry((TObject*)0,Form("first bin (noise): %.0f, off scale if linear",h->GetBinContent(1)),"");
      L->Draw();
      TString d=Form("%s0-%.0f_pe/",OUT,VIEW_HI[v]); gSystem->mkdir(d+"linear_y",true); gSystem->mkdir(d+"log_y",true);
      h->GetXaxis()->SetRangeUser(LIN_FROM,VIEW_HI[v]); double ylin=LIN_YMAX[v]>0?LIN_YMAX[v]:h->GetMaximum()*1.3; h->GetXaxis()->SetRangeUser(0,VIEW_HI[v]);
      savePlot(c,h,d+"linear_y/npe_"+tag[i],false,ylin);
      savePlot(c,h,d+"log_y/npe_"+tag[i],true,h->GetMaximum()*20);
      delete L;
    }
  }
  // all four runs on one plot, each divided by its number of triggers
  for(int lg=0;lg<2;lg++)
  for(int v=0;v<N_VIEW;v++){
    c->Clear(); c->cd(); c->SetLogy(lg); c->SetLeftMargin(0.14);
    TLegend*L=new TLegend(0.46,0.66,0.89,0.88); L->SetTextSize(0.03); L->SetBorderSize(1);
    double ymax=0;
    for(int i=0;i<NR;i++){ TH1D*h=(TH1D*)hs[i]->Clone(Form("nn%d",i)); h->Scale(1.0/trig[i]); h->SetLineColor(col[i]);
      h->SetTitle("Photoelectrons per muon, H1949, all runs;N_{pe};pulses per trigger per bin"); h->GetYaxis()->SetTitleOffset(1.5);
      h->GetXaxis()->SetRangeUser(lg?0:LIN_FROM,VIEW_HI[v]); ymax=std::max(ymax,h->GetMaximum()); h->GetXaxis()->SetRangeUser(0,VIEW_HI[v]);
      h->SetMinimum(lg?0.5/1.8e5:0); h->Draw(i?"hist same":"hist"); L->AddEntry(h,Form("%s (%.0f triggers)",lab[i],trig[i]),"l"); }
    ((TH1*)c->GetListOfPrimitives()->At(0))->SetMaximum(lg?ymax*20:ymax*1.5);
    L->Draw(); c->Modified(); c->Update();
    TString p=Form("%s0-%.0f_pe/npe_all_runs_per_trigger_%s",OUT,VIEW_HI[v],lg?"log":"linear");
    c->SaveAs(p+".pdf"); gSystem->Exec(Form("qlmanage -t -s 1800 -o '%s' '%s.pdf' >/dev/null 2>&1; mv -f '%s.pdf.png' '%s.png'",TString(gSystem->DirName(p+".pdf")).Data(),p.Data(),p.Data(),p.Data()));
    delete L; c->SetLogy(0); c->SetLeftMargin(0.10);
  }
  for(int i=0;i<NR;i++){ printf("%-16s trig %.0f pulses %.0f",tag[i],trig[i],hs[i]->GetEntries());
    for(double m:MARKS) printf("  >%g: %.0f",m,hs[i]->Integral(hs[i]->FindBin(m),hs[i]->GetNbinsX()+1)); printf("  max N_pe %.1f\n",hs[i]->GetBinCenter(hs[i]->FindLastBinAbove(0))); }
}
