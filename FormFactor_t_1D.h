#ifndef FormFactor_t_1D_H
#define FormFactor_t_1D_H

#include "EICvalueconst.h"
#include "FormFactor_settings.h"

using namespace std;

/**********************************************
    Form Factor 1D
        * Parameters:
            Vo: Nuclear density (hard sphere approximation) [fm^-3]
            A: Atomic mass number
                -> taken from g_A, which is scaled with R
            R: Radius of nucleus [fm]   
                -> taken from g_R (FormFactor_settings.h)
            a0: Range of Yukawa potential [fm]
        * Variables:
            t: Four-momentum transfer squared -> t = tx+ty = q^2 [GeV^2]
**********************************************/
class FormFactor_t_1D
{
public:
    FormFactor_t_1D(double A_init, double Vo_init, double R_init, double a0_init, double t_min, double t_max, double bins, 
                    double r_min, double r_max): A(A_init), Vo(Vo_init), R(R_init), a0(a0_init)
    {
        ROOT::Math::IntegratorOneDimOptions::SetDefaultAbsTolerance(1e-4);
        ROOT::Math::IntegratorOneDimOptions::SetDefaultRelTolerance(1e-2);
        ROOT::Math::IntegratorOneDimOptions::SetDefaultIntegrator("Gauss");

        // Initialize |F(t)|^2 TF1
        FFt1 = new TF1("Form Factor: F(t)", calc_FormFactor_t1D, t_min, t_max, 4);
        FFt1->SetParameters(A, Vo, R, a0);

        // Initialize hist
        FF_hist = new TH1D("","", bins, t_min, t_max);
        FF_hist->Sumw2();
        double step2 = t_max/bins;
        for(int i=0;i<bins;i++)
        {
            double t = (i+1)*step2;
            double q = sqrt(t);
            double val = calcFF_1D(q);
            FF_hist->SetBinContent(i+1, val);
        }

        // Initialize TF1 for transform: |F(t)|^2 -> G(r)
        double qq_min = 0, qq_max = 20;
        transform_TF1 = new TF1("Fourier-Bessel Transformation: |F(t)|^{2} -> G(r)", [this, qq_min, qq_max] (double *var, double *par)->double
        {
            double r = var[0];
            Double_t params[] = {r};
            TF1 trans_integral("", trueG1_integrand_dq_1D, qq_min, qq_max, 1);
            trans_integral.SetParameters(params);
            return trans_integral.Integral(qq_min, qq_max, 1e-12);
        }, r_min, r_max, 0);

        // Initialize hist for transform: |F(t)|^2 -> G(r)
        transform_hist = new TH1D("","", bins, r_min, r_max);
        transform_hist->Sumw2();
        double step1 = r_max/bins;
        for(int i=0;i<bins;i++)
        {
            double r = (i+1)*step1;
            double val = trueG1_integral_dq_1D(r);
            transform_hist->SetBinContent(i+1, val);
        }
    }

    // |F(t)|^2 
    static double calc_FormFactor_t1D(double *var, double *par)
    {
        double t = var[0];
        return calcFF_1D(sqrt(t));
    }

    // |F(q)|^2 -> truth used for csv
    static double calcFF_1D(double q)
    {
        if(g_USE_EXP) return g_FF0_SQ * exp(-g_LAMBDA * q*q); // return exponential for test -> 1/(2 pi)^2 normalizes
        if(q==0) return 0;
        double F = calcFF_1D_transform(q);
        return F*F;  // [-]
    }

    // F(q): for transform |F(t)|^2 -> G(r)
    static double calcFF_1D_transform(double q)
    {
        if(g_USE_EXP) return sqrt(g_FF0_SQ) * exp(-0.5 * g_LAMBDA * q*q);
        if(q==0) return 0;
        double A = g_A, Vo = 2.12, R = g_R, a0 = .70;
        const double arg1 = q*R / hbarc;
        const double arg2 = hbarc / q;
        const double sph  = (sin(arg1)-arg1*cos(arg1)) * 4*pi*Vo * arg2*arg2*arg2 / A;
        return sph / (1. + (a0*a0 * q*q/(hbarc*hbarc)));  // [-]
    }

    // Fourier Bessel transformation integrand
    static double trueG1_integrand_dq_1D(double *var, double *par)
    {
        double r = par[0];
        double q = var[0];
        return 2*pi*sqrt(2*pi/r)*sqrt(2*hbarc/(pi*q*r))*sin(q*r/hbarc)*calcFF_1D_transform(q)*sqrt(q)*q*1/hbarc*1/hbarc*1/sqrt(hbarc); //[1/fm^3GeV^2]
    }

    // Integral over q -> G(r)
    static double trueG1_integral_dq_1D(double r)
    {
        double qq_min = 0;
        double qq_max = 20;
        Double_t params[] = {r};
        TF1 f("", trueG1_integrand_dq_1D, qq_min, qq_max, 1);
        f.SetParameters(params);
        return f.Integral(qq_min, qq_max, 1e-12); //[1/fm^3]
    }

    // Functions
    TF1 *getFormFactort_1D() const {return FFt1;}
    TF1 *getTransformedFF_TF1() const {return transform_TF1;}
    TH1D *getTransformedFF_hist() const {return transform_hist;}
    TH1D *getFF_hist() const {return FF_hist;}
    TH1D *get_blocky() const {return h_block;}

private:
    double A, Vo, R, a0;
    TF1 *FFt1, *transform_TF1;
    TH1D *transform_hist, *FF_hist;
    TH1D *h_block;
};

#endif
