static double AlphaS(double t) {
    double scale=has_mu_min ? max(t,mu_min) : t;
    if (scale<=lambda_qcd) throw runtime_error("Coupling below Lambda_QCD");
    double h=log(scale/lambda_qcd);
    return PI/(2*beta1*h)-PI*beta2/(4*pow(beta1,3))*log(2*h)/(h*h);
}
