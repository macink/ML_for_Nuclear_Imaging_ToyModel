#include "FormFactor_settings.h"
#include "FormFactor_resolution_add_wedge_1D.h"
#include "FormFactor_t_1D.h"

#include <TMatrixD.h>
#include <TLegend.h>
#include <TCanvas.h>
#include <TPad.h>
#include <iostream>
#include <fstream>
#include "TComplex.h"
#include "TVector2.h"
#include "TF2.h"
#include "TVirtualFFT.h"
#include "EICvalueconst.h"
#include "TH1D.h"
#include "TF1.h"
#include "TMath.h"
#include "TRandom3.h"
#include <Riostream.h>
#include "TLegendEntry.h"
#include "Math/IFunction.h"
#include <cmath>
#include "TSystem.h"
#include "TAxis.h"
#include "TPaveLabel.h"
#include "TFormula.h"

using namespace std;

/*************************************************************
    Write CSV file with the form factor data for a given nucleus radius R_val
        * Parameters:
            R_val: nuclear radius [fm] 
            use_exp: true -> exponential truth |F|^2 = g_FF0_SQ exp(-lambda t)  (g_FF0_SQ = 137, see settings)
            lambda: exponential slope [GeV^-2]
            fname: output file name
            seed: random seed for the detector smearing (different for each csv file)
            n_smear: independent smeared events per (t, phi) grid point
        * run with: 
            root -l -b -q FormFactor_writeCSV.cxx
*************************************************************/
void write_ff_csv(double R_val, bool use_exp, double lambda, const char* fname, unsigned int seed = 1, int n_smear = 4)
{
    // scales with nuclear volume at fixed density: R = 1.097 A^(1/3), gold = (197, 6.38 fm)
        // R = 6.8 -> A ~ 238 (uranium), R = 5.2 -> A ~ 107 (silver)
    double A_val = 197.0 * pow(R_val / 6.38, 3); 
    g_R = R_val;  g_A = A_val;  g_USE_EXP = use_exp;  g_LAMBDA = lambda;
    gRandom->SetSeed(seed);
    TH1::AddDirectory(kFALSE); // lets function run several times in one ROOT session

    double A = A_val, Vo = 2.12, R = R_val, a0 = 0.7;
    double bins = 500;
    double phi_min = 0, phi_max_cut = pi/12, phi_max_whole = pi/2;
    double sigma = 0.025; // [GeV] detector smearing on qx
    int phi_steps = 50;
    double t_min = 0, t_max = 0.2;
    double r_min = 0, r_max = 15;

    FormFactor_t_1D ff_true(A,Vo,R,a0,t_min,t_max,bins,r_min,r_max);
    TH1D* h_true = ff_true.getFF_hist();

    FormFactor_resolution_add_wedge_1D ff_smeared(A,Vo,R,a0,t_min,t_max,bins,phi_min,phi_max_whole,sigma,r_min,r_max);
    TH1D* h_smeared = ff_smeared.getWedgeRes_hist_1D();

    FormFactor_resolution_add_wedge_1D ff_reco(A,Vo,R,a0,t_min,t_max,bins,phi_min,phi_max_cut,sigma,r_min,r_max);
    TH1D* h_reco = ff_reco.getWedgeRes_hist_1D();

    ofstream csv(fname);
    csv << "t,F_true,F_smeared,F_reco,qy,qx_smeared,omega\n";

    for(int i=1; i<=bins; i++)
    {
        double t = h_true->GetXaxis()->GetBinCenter(i);
        double Ftrue = h_true->GetBinContent(i);
        double Freco = h_reco->GetBinContent(i);
        double Fsmeared = h_smeared->GetBinContent(i);
        double q = sqrt(t);

        for(int j=0; j<phi_steps; j++)  // sets how many events per t bin
        {
            for(int k=0; k<n_smear; k++)
            {
                // each event gets its own random angle (no repeated grid values)
                double phi = gRandom->Uniform(phi_min, phi_max_whole);
                double qx_true = q*sin(phi);
                double qy = q*cos(phi);  

                // each event gets its own random detector smearing on qx
                double qx_smeared = FormFactor_resolution_add_wedge_1D::smear_qx(qx_true, sigma);
                double omega = atan2(fabs(qy), fabs(qx_smeared));

                csv << t << "," << Ftrue << "," << Fsmeared << "," << Freco << ","
                    << qy << "," << qx_smeared << "," << omega << "\n";
            }
        }
}

    csv.close();
    cout << "Wrote CSV: " << fname << "  (R = " << R_val << " fm, A = " << A_val << ", exp = " << use_exp << ", lambda = " << lambda << ")" << endl;
}

// make all of the csv files for different nuclei and an exponential for testing
void make_all()
{
    write_ff_csv(6.38, false, 0, "formfactor_data_R638.csv", 1);   // training data (gold)
    write_ff_csv(6.8, false, 0, "formfactor_data_R68.csv", 2);   // test: uranium (A ~ 238)
    write_ff_csv(6.38, true,  50.0, "formfactor_data_exp.csv", 3);   // test: exponential truth
    write_ff_csv(5.2, false, 0, "formfactor_data_R52.csv", 4);   // test: silver (A ~ 107)
}

// run the whole thing to make all csv files
void FormFactor_writeCSV()
{
    make_all();
}
