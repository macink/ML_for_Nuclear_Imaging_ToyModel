#ifndef FormFactor_resolution_add_wedge_1D_H
#define FormFactor_resolution_add_wedge_1D_H

#include "EICvalueconst.h"
#include "FormFactor_settings.h"

using namespace std;

/**********************************************
    Form Factor with detector resolution and wedge cut 1D
        * Parameters:
            Vo: Nuclear density (hard sphere approximation) [fm^-3]
            A: Atomic mass number
                -> taken from g_A, scaled with R
            R: Radius of nucleus [fm] 
                -> taken from g_R (FormFactor_settings.h)
            a0: Range of Yukawa potential [fm]
        * Variables:
            q: Transverse momentum -> q = sqrt(qx^2+qy^2) [GeV]
            t: Four-momentum transfer squared -> t = tx+ty = q^2 [GeV^2]
**********************************************/
class FormFactor_resolution_add_wedge_1D
{
public:
    FormFactor_resolution_add_wedge_1D(double A_init, double Vo_init, double R_init, double a0_init, double t_min, double t_max, double bins,
                                    double phi_min, double phi_max, double sigma, double r_min, double r_max): A(A_init), Vo(Vo_init), R(R_init), a0(a0_init)
    {
        ROOT::Math::IntegratorOneDimOptions::SetDefaultAbsTolerance(1e-4);
        ROOT::Math::IntegratorOneDimOptions::SetDefaultRelTolerance(1e-2);
        ROOT::Math::IntegratorOneDimOptions::SetDefaultIntegrator("Gauss");

        // Initialize |F(t)|^2 wedge cut TF1
        cutFFt2 = new TF1("Cut Form Factor: |F(t)|^{2}", [this, phi_min, phi_max, sigma] (double *var, double *par)
        {
            double t = var[0];
            TF1 fft2("", FF_cut_wRes, phi_min, phi_max, 2);
            fft2.SetParameters(t, sigma);
            return fft2.Integral(phi_min, phi_max, 1e-12);
        }, t_min, t_max, 0);

        // Initialize histogram
        hist1D = new TH1D("", "", bins, t_min, t_max);
        hist1D->Sumw2();
        for(int i=0;i<bins;i++)
        {
            double t = hist1D->GetXaxis()->GetBinCenter(i+1);
            hist1D->SetBinContent(i+1, cutFFt2->Eval(t));
        }
    }

    // |F(q)|^2 -> inside the smearing integrals
    static double calcFF(double q)
    {
        if(g_USE_EXP) return g_FF0_SQ/(4*pi*pi) * exp(-g_LAMBDA * q*q); // return exponential for test -> 1/(2 pi)^2 normalizes
        double A = g_A, Vo = 2.12, R = g_R, a0 = 0.7;
        const double arg1 = q*R / hbarc;
        const double arg2 = hbarc / q;
        const double arg3 = (sin(arg1)-arg1*cos(arg1)) * 4*pi*Vo * arg2*arg2*arg2 / A;
        double result = 1/(2*pi)*arg3 / (1. + (a0*a0 * q*q/(hbarc*hbarc)));
        return result*result; // [-]
    }

    // Integrand to calculate smearing
        // smears the F(t) distribution
        // gives F(t) for the csv
    static double guassian(double *x, double *par)
    {
        double qy = par[0], qx_prime = par[1], sigma = par[2];
        double qx = x[0]; // integration variable
        double q = sqrt(qx*qx+qy*qy);
        return calcFF(q)*(exp(-(qx-qx_prime)*(qx-qx_prime)/(2*sigma*sigma)) + exp(-(qx+qx_prime)*(qx+qx_prime)/(2*sigma*sigma)));
    }

    // Integral over qx -> new form factor with smearing
    static double FF_wRes(double qy, double qx_prime, double sigma)
    {
        double qqx_min = 0, qqx_max = 20;
        TF1 f("f", guassian, qqx_min, qqx_max, 3);
        f.SetParameters(qy, qx_prime, sigma);
        return f.Integral(qqx_min, qqx_max, 1e-12); // F(qx',qy) [GeV]
    }

    // Integrand for wedge cut
    static double FF_cut_wRes(double *x, double *par)
    {
        double t = par[0], sigma = par[1];
        double phi = x[0]; // integration variable
        double q = sqrt(t), qx_prime = q*sin(phi), qy = q*cos(phi);
        return FF_wRes(qy, qx_prime, sigma); // [GeV^2]
    }
    
    // Detector smearing of one event -> true qx plus a random Gaussian shift
        // gives smeared qx and omega for csv
    static double smear_qx(double qx_true, double sigma)
    {
        return qx_true + gRandom->Gaus(0, sigma);
    }

    // Functions
    TF1 *getWedgeRes_fun_1D() const {return cutFFt2;}
    TH1D *getWedgeRes_hist_1D() const {return hist1D;}

private:
    double A, Vo, R, a0;
    TF1 *cutFFt2;
    TH1D *hist1D;
};

#endif
