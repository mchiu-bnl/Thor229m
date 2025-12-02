#include <cmath>
#include <TF1.h>

void headlight()
{
  double beta = 0.692374; // Booster
  TF1 *f_headlight = new TF1("headlight","acos((cos(x)+[0])/(1+[0]*cos(x)))",-M_PI,M_PI);
  f_headlight->SetParameter(0,0.692374);  // Booster

  TF1 *f_headlight2 = new TF1("headlight2","acos((cos(x)+[0])/(1+[0]*cos(x)))",-M_PI,M_PI);
  f_headlight2->SetParameter(0,0.996358);  // AGS
  f_headlight2->SetLineColor(4);

  TCanvas *ac[10];
  int icv = 0;
  ac[icv] = new TCanvas("c_headlight","headlight",800,600);
  f_headlight->Draw();
  f_headlight2->Draw("same");
  icv++;

  // angle of acceptance for gamma decay
  //TF1 *f_angle = new TF1("acceptangle","(180/3.14159)*atan2([0],x)",0.1,10);
  TF1 *f_angle = new TF1("acceptangle","atan2([0],x)",0.1,10);
  f_angle->SetParameter(0,0.05); // radius of photodetector disk [m]
  ac[icv] = new TCanvas("c_angle","angle",800,600);
  f_angle->Draw();
  icv++;

  // Fraction of solid angle as a function of z
  TF1 *f_fsolidangle = new TF1("frac_solidangle","(1.0/6.28318)*(1-([0]-(x/sqrt([1]*[1]+x*x)))/([0]*(x/sqrt([1]*[1]+x*x))-1))",0.1,10);
  f_fsolidangle->SetParameter(0,beta); // Th229 velocity
  f_fsolidangle->SetParameter(1,0.05); // radius of photodetector
  TF1 *f_fsolidangle2 = (TF1*)f_fsolidangle->Clone();
  beta = 0.962; // AGS at 3.44 GeV/u, for Yag
  f_fsolidangle2->SetParameter(0,beta); // Th229 velocity
  f_fsolidangle2->SetParameter(1,0.05); // radius of photodetector
  f_fsolidangle2->SetName("frac_solidangle2");
  f_fsolidangle2->SetLineColor(4);
  ac[icv] = new TCanvas("c_fracangle","fraction solid angle",800,600);
  f_fsolidangle2->Draw();
  f_fsolidangle2->GetHistogram()->SetXTitle("z [m]");
  f_fsolidangle2->GetHistogram()->SetYTitle("Acceptance");
  f_fsolidangle->Draw("same");
  TLegend *leg = new TLegend(0.6,0.8,0.95,0.95);
  leg->AddEntry(f_fsolidangle,"Booster","l");
  leg->AddEntry(f_fsolidangle2,"AGS","l");
  leg->Draw();

  double integ_fraction = f_fsolidangle->Integral(0.1,10);
  double integ_fraction2 = f_fsolidangle2->Integral(0.1,10);
  cout << "fraction " << integ_fraction << "\t" << integ_fraction2 << endl;

  icv++;

}
