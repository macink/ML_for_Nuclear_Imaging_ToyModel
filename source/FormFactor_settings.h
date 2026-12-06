#ifndef FormFactor_settings_H
#define FormFactor_settings_H

#include <cmath>

using namespace std;

/*****************************************************************
    Settings shared by every form factor function
        * write_ff_csv() sets these before building the histograms
        * one function can write a CSV for any nuclear radius or 
        * for an exponential truth
 *****************************************************************/

static double g_R = 6.38; // nuclear radius [fm]
static double g_A = 197; // mass number; set from g_R by write_ff_csv (A = 197 (R/6.38)^3)
static bool g_USE_EXP = false; // true = exponential truth instead of the form factor
static double g_LAMBDA = 50.0; // exponential slope [GeV^-2] -> |F|^2 = g_FF0_SQ * exp(-g_LAMBDA * t)

/*----------------------
|F(t=0)|^2 
    F(0) = (4 pi/3) Vo R^3 / A  
        -> (sin x - x cos x -> x^3/3, Yukawa factor -> 1)
        -> gold -> Vo = 2.12, R = 6.38, A = 197  
        -> F(0) = 11.71, |F(0)|^2 = 137.0
A is scaled with R^3, 
    - this is the same for every nucleus
    - exponential test curve starts at the same height as the form factor
-------------------------*/

static const double g_FF0_SQ = pow(4.0 * M_PI/3.0 * 2.12 * pow(6.38, 3)/197.0, 2);

#endif
