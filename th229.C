#include <cmath>

const double C{299.792458}; // [mm / ns]
const double h{6.626e-34};  // [J-s]
const double hC{h*C*1e6};   // [J-m]
const double r_th229 = 1.2e-12*pow(229,1./3.);  // mm
const double A_th229 = M_PI*r_th229*r_th229;    // mm^2 (black disk limit)

TH2 *h2_thcross{nullptr}; // th229 prob (area coverage of th229)
TH2 *h2_ngamma{nullptr};  // ngamma
TH2 *h2_ncoll{nullptr};   // num collisions

TF1 *lambda_vs_gamma{nullptr};

void th229_collide()
{
  double E_gamma = hC/347.15e-9; // energy of one photon [J]
  double N_gamma = 1e-6/E_gamma;  // For 1 uJ per pulse
  cout << "Gamma: " << E_gamma << "\t" << N_gamma << endl;
  //double gxsigma = 1.0;  // mm
  //double gysigma = 1.0;  // mm
  double gxsigma = 0.3;  // mm
  double gysigma = 0.3;  // mm
  double gzsigma = 1*C;  // mm (1 ns RMS)
  TF3 *gbunch3 = new TF3("gbunch3","gaus(x)*gaus(y)*gaus(z)",-6*gxsigma,6*gxsigma,-6*gysigma,6*gysigma,-6*gzsigma,6*gzsigma);
  TF2 *gbunch2 = new TF2("gbunch2","gaus(x)*gaus(y)",-6*gxsigma,6*gxsigma,-6*gysigma,6*gysigma);
  gbunch3->SetParameters(1/(sqrt(2*M_PI)*gxsigma),0,gxsigma,1/(sqrt(2*M_PI)*gysigma),0,gysigma,1/(sqrt(2*M_PI)*gzsigma),0,gzsigma);
  gbunch2->SetParameters(1/(sqrt(2*M_PI)*gxsigma),0,gxsigma,1/(sqrt(2*M_PI)*gysigma),0,gysigma);

  double ginteg2 = gbunch2->Integral(-6,6,-6,6);
  double ginteg3 = gbunch3->Integral(-6,6,-6,6,-6,6);
  cout << ginteg2 << "\t" << ginteg3 << endl;

  double N_th229 = 1e9;   // num th229 per bunch
  double txsigma = 0.3;  // mm
  double tysigma = 0.3;  // mm
  double tzsigma = 300;  // mm
  TF3 *tbunch3 = new TF3("tbunch3","gaus(x)*gaus(y)*gaus(z)",-6*txsigma,6*txsigma,-6*tysigma,6*tysigma,-6*tzsigma,6*tzsigma);
  TF2 *tbunch2 = new TF3("tbunch2","gaus(x)*gaus(y)",-6*txsigma,6*txsigma,-6*tysigma,6*tysigma);
  tbunch3->SetParameters(1/(sqrt(2*M_PI)*txsigma),0,txsigma,1/(sqrt(2*M_PI)*tysigma),0,tysigma,1/(sqrt(2*M_PI)*tzsigma),0,tzsigma);
  tbunch2->SetParameters(1/(sqrt(2*M_PI)*txsigma),0,txsigma,1/(sqrt(2*M_PI)*tysigma),0,tysigma);

  double tinteg2 = gbunch2->Integral(-6,6,-6,6);
  double tinteg3 = gbunch3->Integral(-6,6,-6,6,-6,6);
  cout << tinteg2 << "\t" << tinteg3 << endl;

  // Get cross-sections for th229
  h2_thcross = new TH2D("h2_thcross","thcross(x,y)",100,-5*txsigma,5*txsigma,100,-5*tysigma,5*tysigma);
  h2_ngamma = (TH2*)h2_thcross->Clone("h2_ngamma");
  h2_ncoll = (TH2*)h2_thcross->Clone("h2_ncoll");

  double N_coll{0.};

  int nbinsx = h2_thcross->GetNbinsX();
  int nbinsy = h2_thcross->GetNbinsY();
  for (int ixbin=1; ixbin<=nbinsx; ixbin++)
  {
    double x = h2_thcross->GetXaxis()->GetBinCenter( ixbin );
    double dx = h2_thcross->GetXaxis()->GetBinWidth( ixbin );
    for (int iybin=1; iybin<=nbinsy; iybin++)
    {
      double y = h2_thcross->GetYaxis()->GetBinCenter( iybin );
      double dy = h2_thcross->GetYaxis()->GetBinWidth( iybin );
      double A_tot = dx*dy;   // Area in this square
      double Area_th229 = N_th229*tbunch2->Integral(x-dx/2,x+dx/2,y-dy/2,y+dy/2)*A_th229; // area covered by th229 in bin
      double P_th229 = Area_th229/A_tot;

      double n_gamma = N_gamma*gbunch2->Integral(x-dx/2,x+dx/2,y-dy/2,y+dy/2);   // num gammas in bin
      double n_coll = n_gamma*P_th229;
      N_coll += n_coll;
      cout << x << "\t" << y << "\t" << Area_th229 << "\t" << A_tot << "\t" << P_th229
        << "\t" << n_gamma << "\t" << n_coll << endl;

      h2_thcross->SetBinContent(ixbin,iybin,P_th229);
      h2_ngamma->SetBinContent(ixbin,iybin,n_gamma);
      h2_ncoll->SetBinContent(ixbin,iybin,n_gamma*P_th229);
    }
  }
  cout << "Ncoll " << N_coll << endl;

}

// boost effects
void th229_boost(const int acc = 0)
{
  double egamma = 8.35574;  // Th229 line energy [eV]
  double wl_gamma = 148.;  // Th229 line wavelength [nm]
                            //
  // 0 = Booster, 1 = AGS
  double Ebeam = 1.3;
  if ( acc == 1 )
  {
    cout << "AGS" << endl;
    Ebeam = 11;
  }
  else
  {
    cout << "Booster" << endl;
  }

  double gbeam = Ebeam/0.938;
  double vbeam = sqrt(1.0-1.0/(gbeam*gbeam));
  double wl_beam = wl_gamma*sqrt((1.0+vbeam)/(1.0-vbeam));

  cout << Ebeam << "\t" << gbeam << "\t" << vbeam << "\t" << wl_beam << endl;

  double wl_yag = 1064; // [nm]
  double r_yag = wl_yag/wl_gamma;
  double v_yag = (r_yag*r_yag - 1.0)/(r_yag*r_yag + 1.0);
  double g_yag = sqrt(1.0/(1.0-v_yag*v_yag));
  cout << "boost gamma to excite with yag " << g_yag << "\t" << v_yag << "\t" << g_yag*0.938 << endl;
}

void th229()
{
  th229_boost(0);
  th229_boost(1);

  cout << "r_th229 " << r_th229 << endl;
  cout << "A_th229 " << A_th229 << endl;
  th229_collide();
  h2_thcross->Draw("colz");
  h2_ncoll->Draw("colz");
}
