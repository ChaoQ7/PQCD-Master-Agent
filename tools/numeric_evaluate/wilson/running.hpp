// B2pik archived LO Q1...Q10 evolution; original formulas and literals retained.
// This profile is fixed to mb=4.8 GeV, nf_low=4, Lambda4=.25 GeV.
#pragma once
#include <cmath>
#include <stdexcept>
namespace pqcd_wilson {
using std::log; using std::pow;


class Running
{
public:
	Running() { setnf(); setLambda(); setmmbq(); settype(1); }
	void setnf(const double& A_nf = 4.) {w_nf = A_nf; };
	void  setLambda(const double& A_Lambda = 0.25) {LambdaQCD = A_Lambda;}
	void setmmbq(const double& A_mbq = 4.8) { mbq = A_mbq; }
	void settype(int type);
	double W_num(double& t, int a_n);
	//double F_num(double& t, std::string channel);
private:
	double(Running::* num)(double& t, int a_n);
	double A_num(double& t, int a_n);
	double C_num(double& t, int c_n);
	double x_C1, x_C2, x_C3, x_C4;
	double w_nf, LambdaQCD, mbq;
	double Pi = 3.1415926, mw = 80.42;
	double Wilsonw(int tyy, double aa);
	double Wilsonb(int tyy, double aa);
	double x_alphas(double u);
	//std::vector<double> wil_A;
};

//only scale input, an,cn corresponding to a1-10,c1-10
inline void Running::settype(int type)
{
	switch (type)
	{
	case 0: num = &Running::A_num;
		break;
	case 1: num = &Running::C_num;
		break;
	case 2: num = &Running::A_num;
		break;
	case 3: num = &Running::C_num;
		break;
	default:
		break;
	}
}

inline double Running::W_num(double& t, int a_n){
	return (this->*num)(t, a_n);
}

inline double Running::A_num(double& t, int a_n)
{
	double aa;
	if (t > mbq){
		aa = log(pow(mw, 2.) / pow(0.193351984, 2.)) / log(pow(t, 2.) / pow(0.193351984, 2.));
		if (1 == a_n)
			return (Wilsonw(2, aa) + Wilsonw(1, aa) / 3.);
		else if (2 == a_n) return (Wilsonw(1, aa) + Wilsonw(2, aa) / 3.);
		else if (1 == a_n % 2) return (Wilsonw(a_n, aa) + Wilsonw(a_n + 1, aa) / 3.);
		else if (0 == a_n % 2) return (Wilsonw(a_n, aa) + Wilsonw(a_n - 1, aa) / 3.);
		else return 0;
	}
	else{
		aa = x_alphas(t) / x_alphas(mbq);
		if (1 == a_n)
			return (Wilsonb(2, aa) + Wilsonb(1, aa) / 3.);
		else if (2 == a_n) return (Wilsonb(1, aa) + Wilsonb(2, aa) / 3.);
		else if (1 == a_n % 2) return (Wilsonb(a_n, aa) + Wilsonb(a_n + 1, aa) / 3.);
		else if (0 == a_n % 2) return (Wilsonb(a_n, aa) + Wilsonb(a_n - 1, aa) / 3.);
		else return 0;
	}
}

inline double Running::C_num(double& t, int c_n)
{
	double aa;
	if (t > mbq) {
		aa = log(pow(mw, 2.) / pow(0.193351984, 2.)) / log(pow(t, 2.) / pow(0.193351984, 2.));
		return Wilsonw(c_n, aa);
	}
	else {
		aa = x_alphas(t) / x_alphas(mbq);
		return Wilsonb(c_n, aa);
	}
}


inline double Running::x_alphas(double u)
{
	return Pi / ((33. - 2. * w_nf) / 12. * log(pow(u, 2) / pow(LambdaQCD, 2)));
}

inline double Running::Wilsonw(int tyy, double aa)
{
	double         amw = 80.41,
		xt = pow(173.8, 2) / pow(amw, 2),
		beta5 = (33. - 2. * 5.) / 12.,
		asw = Pi / beta5 / log(pow(amw, 2) / pow(0.193, 2));

	if (aa < 1.)
	{
		aa = 1.;
	}

	double b0 = (xt / (1. - xt) + xt / pow((xt - 1.), 2) * log(xt)) / 4.,
		c0 = xt * ((xt - 6.) / (xt - 1.) + (3. * xt + 2.) / pow((xt - 1.), 2) * log(xt)) / 8.,
		d0 = -4. / 9. * log(xt) + (-19. * pow(xt, 3) + 25. * pow(xt, 2)) / pow((xt - 1.), 3) / 36. + pow(xt, 2) * (5. * pow(xt, 2) - 2. * xt - 6.) / pow((xt - 1.), 4) * log(xt) / 18.,
		e0 = -2. / 3. * (log(xt)) + xt * (pow(xt, 2) + 11. * xt - 18.) / pow((xt - 1.), 3) / 12. + pow(xt, 2) * (4. * pow(xt, 2) - 16. * xt + 15.) / pow((xt - 1.), 4) * log(xt) / 6.;


	double c7w = (4. * c0 + d0) / 132. / 6. / Pi,
		c9w = (4. * c0 + d0 + (10. * b0 - 4. * c0) / 0.23124) / 132. / 6. / Pi,
		c4 = asw / 8. / Pi * e0,
		c6 = c4,
		c5 = -asw / 24. / Pi * e0 + (2. * b0 + c0) / 0.23124 / 132. / 6. / Pi,
		c3 = c5;

	switch (tyy)
	{
	case 1:
		return 0.5 * pow(aa, -6. / 23.) - 0.5 * pow(aa, 12. / 23.);
		break;
		//****************************************************************************************
	case 2:
		return 0.5 * pow(aa, -6. / 23.) + 0.5 * pow(aa, 12. / 23.);
		break;
		//****************************************************************************************
	case 3:
		return 0.0510 * pow(aa, -0.4086) - 0.0714 * pow(aa, -6. / 23.) + 0.0054 * pow(aa, -0.1456) - 0.1403 * pow(aa, 0.4230) - 0.0113 * pow(aa, 0.8994)
			+ 1. / 6. * pow(aa, 12. / 23.)
			+ c9w * (-0.0325 * pow(aa, -0.4086) + 0.0357 * pow(aa, -6. / 23.) - 0.0016 * pow(aa, -0.1456) + 0.2342 * pow(aa, 0.4230) - 0.25 * pow(aa, 12. / 23.) + 0.0141 * pow(aa, 0.8994)) + c7w * (-0.0063 * pow(aa, -0.4086) + 0.01629 * pow(aa, -0.1456) - 0.0185 * pow(aa, 0.4230) + 0.0085 * pow(aa, 0.8994))
			+ c4 * (0.3287 * pow(aa, -0.4086) + 0.0424 * pow(aa, -0.1456) - 0.3263 * pow(aa, 0.4230) - 0.0448 * pow(aa, 0.8994))
			+ c3 * (0.2868 * pow(aa, -0.4086) + 0.0491 * pow(aa, -0.1456) + 0.6579 * pow(aa, 0.4230) + 0.0061 * pow(aa, 0.8994))
			+ c5 * (-0.0629 * pow(aa, -0.4086) + 0.1629 * pow(aa, -0.1456) - 0.1846 * pow(aa, 0.4230) + 0.0846 * pow(aa, 0.8994))
			+ c6 * (0.0447 * pow(aa, -0.4086) - 0.0063 * pow(aa, -0.1456) - 0.2610 * pow(aa, 0.4230) + 0.2226 * pow(aa, 0.8994));
		break;
		//****************************************************************************************
	case 4:
		return 0.0984 * pow(aa, -0.4086) - 0.0714 * pow(aa, -6. / 23.) + 0.0026 * pow(aa, -0.1456) + 0.1214 * pow(aa, 0.4230)
			- 1. / 6. * pow(aa, 12. / 23.) + 0.0156 * pow(aa, 0.8994) //
			+ c9w * (-0.0627 * pow(aa, -0.4086) + 0.0357 * pow(aa, -6. / 23.) - 0.0008 * pow(aa, -0.1456) - 0.2027 * pow(aa, 0.4230)
				+ 0.25 * pow(aa, 12. / 23.) - 0.0196 * pow(aa, 0.8994)) //
			+ c7w * (-0.0122 * pow(aa, -0.4086) + 0.0079 * pow(aa, -0.1456) + 0.0160 * pow(aa, 0.4230) - 0.0117 * pow(aa, 0.8994))
			+ c6 * (0.0864 * pow(aa, -0.4086) - 0.0031 * pow(aa, -0.1456) + 0.2259 * pow(aa, 0.4230) - 0.3092 * pow(aa, 0.8994))
			+ c5 * (-0.1215 * pow(aa, -0.4086) + 0.0793 * pow(aa, -0.1456) + 0.1597 * pow(aa, 0.4230) - 0.1175 * pow(aa, 0.8994))
			+ c3 * (0.5539 * pow(aa, -0.4086) + 0.0239 * pow(aa, -0.1456) - 0.5693 * pow(aa, 0.4230) - 0.0085 * pow(aa, 0.8994))
			+ c4 * (0.6348 * pow(aa, -0.4086) + 0.0206 * pow(aa, -0.1456) + 0.2823 * pow(aa, 0.4230) + 0.0623 * pow(aa, 0.8994));
		break;
		//****************************************************************************************
	case 5:
		return  -0.0397 * pow(aa, -0.4086) + 0.0304 * pow(aa, -0.1456) + 0.0117 * pow(aa, 0.4230) - 0.0025 * pow(aa, 0.8994)
			+ c9w * (0.0253 * pow(aa, -0.4086) - 0.0089 * pow(aa, -0.1456) - 0.0195 * pow(aa, 0.4230) + 0.0031 * pow(aa, 0.8994))
			+ c7w * (0.0049 * pow(aa, -0.4086) + 0.0917 * pow(aa, -0.1456) - 0.1 * pow(aa, (-3. / 23.)) + 0.0015 * pow(aa, 0.4230) + 0.0019 * pow(aa, 0.8994))
			+ c4 * (-0.2559 * pow(aa, -0.4086) + 0.2385 * pow(aa, -0.1456) + 0.0271 * pow(aa, 0.4230) - 0.0098 * pow(aa, 0.8994))
			+ c3 * (-0.2233 * pow(aa, -0.4086) + 0.2767 * pow(aa, -0.1456) - 0.0547 * pow(aa, 0.4230) + 0.0013 * pow(aa, 0.8994))
			+ c5 * (0.0490 * pow(aa, -0.4086) + 0.9171 * pow(aa, -0.1456) + 0.0154 * pow(aa, 0.4230) + 0.0185 * pow(aa, 0.8994))
			+ c6 * (-0.0348 * pow(aa, -0.4086) - 0.0357 * pow(aa, -0.1456) + 0.0217 * pow(aa, 0.4230) + 0.0488 * pow(aa, 0.8994));
		break;
		//****************************************************************************************
	case 6:
		return 0.0335 * pow(aa, -0.4086) - 0.0112 * pow(aa, -0.1456) + 0.0239 * pow(aa, 0.4230) - 0.0462 * pow(aa, 0.8994)
			+ c9w * (-0.0213 * pow(aa, -0.4086) + 0.0033 * pow(aa, -0.1456) - 0.0399 * pow(aa, 0.4230) + 0.0579 * pow(aa, 0.8994))
			+ c7w * (-0.0041 * pow(aa, -0.4086) - 0.0337 * pow(aa, -0.1456) + pow(aa, -3. / 23.) / 30. + 0.0031 * pow(aa, 0.4230) + 0.0347 * pow(aa, 0.8994) - pow(aa, 24. / 23.) / 30.)
			+ c4 * (0.2160 * pow(aa, -0.4086) - 0.0877 * pow(aa, -0.1456) + 0.0555 * pow(aa, 0.4230) - 0.1839 * pow(aa, 0.8994))
			+ c3 * (0.1885 * pow(aa, -0.4086) - 0.1017 * pow(aa, -0.1456) - 0.1120 * pow(aa, 0.4230) + 0.0251 * pow(aa, 0.8994))
			+ c5 * (-0.0414 * pow(aa, -0.4086) - 0.3370 * pow(aa, -0.1456) + 0.0314 * pow(aa, 0.4230) + 0.3469 * pow(aa, 0.8994))
			+ c6 * (0.0294 * pow(aa, -0.4086) + 0.0131 * pow(aa, -0.1456) + 0.0444 * pow(aa, 0.4230) + 0.9131 * pow(aa, 0.8994));
		break;
		//****************************************************************************************
	case 7:
		return c7w * pow(aa, -3. / 23.);
		break;
		//****************************************************************************************
	case 8:
		return c7w * (-pow(aa, -3. / 23.) + pow(aa, 24. / 23.)) / 3.;
		break;
		//****************************************************************************************
	case 9:
		return c9w * (0.5 * pow(aa, -6. / 23.) + 0.5 * pow(aa, 12. / 23.));
		break;
		//****************************************************************************************
	case 10:
		return c9w * (0.5 * pow(aa, -6. / 23.) - 0.5 * pow(aa, 12. / 23.));
		break;
	default:
		return 0;
		break;
	}
}


inline double Running::Wilsonb(int tyy, double aa)
{
	if (aa < 1.)
	{
		aa = 1.;
	}
	double c1 = -0.27033535,
		c2 = 1.11879098,
		c3 = 0.0126053,
		c4 = -0.02694983,
		c5 = 0.00847361,
		c6 = -0.03259826,
		c7 = 0.00108502,
		c8 = 0.00039601,
		c9 = -0.00894514,
		c10 = 0.00216143;
	switch (tyy)
	{
	case 1:
		return c2 * (pow(aa, -6. / 25.) - pow(aa, 12. / 25.)) / 2. + c1 * (pow(aa, -6. / 25.) + pow(aa, 12. / 25.)) / 2.;
		break;
		//****************************************************************************************
	case 2:
		return c2 * (pow(aa, -6. / 25.) + pow(aa, 12. / 25.)) / 2. + c1 * (pow(aa, -6. / 25.) - pow(aa, 12. / 25.)) / 2.;
		break;
		//****************************************************************************************
	case 3:
		return c4 * (0.3606 * pow(aa, -0.3469) + 0.03166 * pow(aa, -0.1317) - 0.3626 * pow(aa, 0.4201) - 0.0297 * pow(aa, 0.8451))
			+ c10 * (0.0149 * pow(aa, -0.3469) - 0.0020 * pow(aa, -0.1317) - 0.4981 * pow(aa, 0.4201) + 0.5 * pow(aa, 12. / 25.) - 0.0148 * pow(aa, 0.8451))
			+ c2 * (0.0651 * pow(aa, -0.3469) - 0.0833 * pow(aa, -6. / 25.) + 0.0046 * pow(aa, -0.1317)
				- 0.2265 * pow(aa, 0.4201) + 0.25 * pow(aa, 12. / 25.) - 0.0099 * pow(aa, 0.8451))
			+ c3 * (0.3308 * pow(aa, -0.3469) + 0.0356 * pow(aa, -0.1317) + 0.6337 * pow(aa, 0.4201) - 0.0001 * pow(aa, 0.8451))
			+ c1 * (0.0502 * pow(aa, -0.3469) - 0.0833 * pow(aa, -6. / 25.) + 0.0066 * pow(aa, -0.1317) + 0.2717 * pow(aa, 0.4201) - 0.25 * pow(aa, 12. / 25.) + 0.0049 * pow(aa, 0.8451))
			+ c9 * (-0.0149 * pow(aa, -0.3469) + 0.0020 * pow(aa, -0.1317) + 0.4981 * pow(aa, 0.4201) - 0.5 * pow(aa, 12. / 25.) + 0.0148 * pow(aa, 0.8451))
			+ c5 * (-0.0598 * pow(aa, -0.3469) + 0.1371 * pow(aa, -0.1317) - 0.1473 * pow(aa, 0.4201) + 0.0700 * pow(aa, 0.8451))
			+ c6 * (0.0377 * pow(aa, -0.3469) - 0.0045 * pow(aa, -0.1317) - 0.2210 * pow(aa, 0.4201) + 0.18775 * pow(aa, 0.8451))
			+ c7 * (-0.0150 * pow(aa, -0.3469) + 0.0343 * pow(aa, -0.1317) - 0.0368 * pow(aa, 0.4201) + 0.0175 * pow(aa, 0.8451))
			+ c8 * (0.009 * pow(aa, -0.3469) - 0.0011 * pow(aa, -0.1317) - 0.0553 * pow(aa, 0.4201) + 0.0469 * pow(aa, 0.8451));
		break;
		//****************************************************************************************
	case 4:
		return c6 * (0.0640 * pow(aa, -0.3469) - 0.0021 * pow(aa, -0.1317) + 0.2018 * pow(aa, 0.4201) - 0.2637 * pow(aa, 0.8451))
			+ c5 * (-0.10156 * pow(aa, -0.3469) + 0.06538 * pow(aa, -0.1317) + 0.1345 * pow(aa, 0.4201) - 0.09836 * pow(aa, 0.8451))
			+ c9 * (-0.02528 * pow(aa, -0.3469) + 0.0009 * pow(aa, -0.1317) - 0.4549 * pow(aa, 0.4201) + 0.5 * pow(aa, 12. / 25.) - 0.0207 * pow(aa, 0.8451))
			+ c1 * (0.08515 * pow(aa, -0.3469) - 0.0833 * pow(aa, -6. / 25.) + 0.0031 * pow(aa, -0.1317)
				- 0.24809 * pow(aa, 0.4201) + 0.25 * pow(aa, 12. / 25.) - 0.00688 * pow(aa, 0.8451))
			+ c3 * (0.5615 * pow(aa, -0.3469) + 0.01699 * pow(aa, -0.1317) - 0.5787 * pow(aa, 0.4201) + 0.0002 * pow(aa, 0.8451))
			+ c2 * (0.1104 * pow(aa, -0.3469) - 0.0833 * pow(aa, -6. / 25.) + 0.0022 * pow(aa, -0.1317)
				+ 0.2068 * pow(aa, 0.4201) - 0.25 * pow(aa, 12. / 25.) + 0.0139 * pow(aa, 0.8451))
			+ c10 * (0.0253 * pow(aa, -0.3469) - 0.0009 * pow(aa, -0.1317) + 0.4549 * pow(aa, 0.4201) - 0.5 * pow(aa, 12. / 25.) + 0.0207 * pow(aa, 0.8451))
			+ c4 * (0.6121 * pow(aa, -0.3469) + 0.0151 * pow(aa, -0.1317) + 0.3311 * pow(aa, 0.4201) + 0.0417 * pow(aa, 0.8451))
			+ c8 * (0.0160 * pow(aa, -0.3469) - 0.0005 * pow(aa, -0.1317) + 0.0505 * pow(aa, 0.4201) - 0.0659 * pow(aa, 0.8451))
			+ c7 * (-0.0254 * pow(aa, -0.3469) + 0.0163 * pow(aa, -0.1317) + 0.0336 * pow(aa, 0.4201) - 0.0246 * pow(aa, 0.8451));
		break;
		//****************************************************************************************
	case 5:
		return c4 * (-0.2291 * pow(aa, -0.3469) + 0.2167 * pow(aa, -0.1317) + 0.0192 * pow(aa, 0.4201) - 0.0067 * pow(aa, 0.8451))
			+ c10 * (-0.0095 * pow(aa, -0.3469) - 0.0136 * pow(aa, -0.1317) + 0.0264 * pow(aa, 0.4201) - 0.0034 * pow(aa, 0.8451))
			+ c2 * (-0.0413 * pow(aa, -0.3469) + 0.0316 * pow(aa, -0.1317) + 0.0120 * pow(aa, 0.4201) - 0.0022 * pow(aa, 0.8451))
			+ c3 * (-0.2102 * pow(aa, -0.3469) + 0.2438 * pow(aa, -0.1317) - 0.0336 * pow(aa, 0.4201))
			+ c1 * (-0.0319 * pow(aa, -0.3469) + 0.0452 * pow(aa, -0.1317) - 0.0144 * pow(aa, 0.4201) + 0.0011 * pow(aa, 0.8451))
			+ c9 * (0.0095 * pow(aa, -0.3469) + 0.0136 * pow(aa, -0.1317) - 0.0264 * pow(aa, 0.4201) + 0.0034 * pow(aa, 0.8451))
			+ c5 * (0.0380 * pow(aa, -0.3469) + 0.9382 * pow(aa, -0.1317) + 0.0078 * pow(aa, 0.4201) + 0.0159 * pow(aa, 0.8451))
			+ c6 * (-0.0240 * pow(aa, -0.3469) - 0.0305 * pow(aa, -0.1317) + 0.0117 * pow(aa, 0.4201) + 0.0427 * pow(aa, 0.8451))
			+ c8 * (-0.0060 * pow(aa, -0.3469) - 0.0076 * pow(aa, -0.1317) + 0.0029 * pow(aa, 0.4201) + 0.0107 * pow(aa, 0.8451))
			+ c7 * (0.0095 * pow(aa, -0.3469) + 0.2346 * pow(aa, -0.1317) - 0.25 * pow(aa, -3. / 25.) + 0.0020 * pow(aa, 0.4201) + 0.0040 * pow(aa, 0.8451));
		break;
		//****************************************************************************************
	case 6:
		return c4 * (0.1825 * pow(aa, -0.3469) - 0.0784 * pow(aa, -0.1317) + 0.0449 * pow(aa, 0.4201) - 0.14894 * pow(aa, 0.8451))
			+ c10 * (0.0075 * pow(aa, -0.3469) + 0.0049 * pow(aa, -0.1317) + 0.0617 * pow(aa, 0.4201) - 0.07412 * pow(aa, 0.8451))
			+ c2 * (0.0329 * pow(aa, -0.3469) - 0.0114 * pow(aa, -0.1317) + 0.0280 * pow(aa, 0.4201) - 0.0495 * pow(aa, 0.8451))
			+ c3 * (0.1674 * pow(aa, -0.3469) - 0.0882 * pow(aa, -0.1317) - 0.0784 * pow(aa, 0.4201) - 0.0007 * pow(aa, 0.8451))
			+ c1 * (0.0254 * pow(aa, -0.3469) - 0.0163 * pow(aa, -0.1317) - 0.0336 * pow(aa, 0.4201) + 0.0246 * pow(aa, 0.8451))
			+ c9 * (-0.0075 * pow(aa, -0.3469) - 0.0049 * pow(aa, -0.1317) - 0.0617 * pow(aa, 0.4201) + 0.07412 * pow(aa, 0.8451))
			+ c5 * (-0.0303 * pow(aa, -0.3469) - 0.3395 * pow(aa, -0.1317) + 0.0182 * pow(aa, 0.4201) + 0.35157 * pow(aa, 0.8451))
			+ c6 * (0.0191 * pow(aa, -0.3469) + 0.0110 * pow(aa, -0.1317) + 0.0274 * pow(aa, 0.4201) + 0.94253 * pow(aa, 0.8451))
			+ c8 * (0.0048 * pow(aa, -0.3469) + 0.0028 * pow(aa, -0.1317) + 0.0068 * pow(aa, 0.4201) + 0.2356 * pow(aa, 0.8451) - 0.25 * pow(aa, 24. / 25.))
			+ c7 * (-0.0076 * pow(aa, -0.3469) - 0.0849 * pow(aa, -0.1317) + 0.0833 * pow(aa, -3. / 25.)
				+ 0.0046 * pow(aa, 0.4201) + 0.0879 * pow(aa, 0.8451) - 0.0833 * pow(aa, 24. / 25.));

		break;
		//****************************************************************************************
	case 7:
		return c7 * pow(aa, -3. / 25.);
		break;
		//****************************************************************************************
	case 8:
		return c7 * (-pow(aa, -3. / 25.) + pow(aa, 24. / 25.)) / 3. + c8 * pow(aa, 24. / 25.);
		break;
		//****************************************************************************************
	case 9:
		return c10 * (0.5 * pow(aa, -6. / 25.) - 0.5 * pow(aa, 12. / 25.)) + c9 * (0.5 * pow(aa, -6. / 25.) + 0.5 * pow(aa, 12. / 25.));
		break;
		//****************************************************************************************
	case 10:
		return c9 * (0.5 * pow(aa, -6. / 25.) - 0.5 * pow(aa, 12. / 25.)) + c10 * (0.5 * pow(aa, -6. / 25.) + 0.5 * pow(aa, 12. / 25.));
		break;
	default:
		return 0;
		break;
	}
}

inline double WilsonC(double slot, double scale) {
    if (!std::isfinite(slot) || slot != std::floor(slot) || slot < 1 || slot > 10)
        throw std::runtime_error("WilsonC requires an integer four-quark index 1...10");
    if (!std::isfinite(scale) || scale <= .25)
        throw std::runtime_error("Wilson scale must be finite and above Lambda4=.25 GeV");
    static Running running;
    const double result = running.W_num(scale, static_cast<int>(slot));
    if (!std::isfinite(result)) throw std::runtime_error("Nonfinite Wilson coefficient");
    return result;
}
} // namespace pqcd_wilson
