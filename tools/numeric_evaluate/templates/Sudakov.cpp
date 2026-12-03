static double SudakovS(double q, double b) {
    if (b<=0 || b*lambda_qcd>=1) throw runtime_error("Sudakov radial domain");
    double B=log(1/(b*lambda_qcd));
    double H=max(log(max(q,lambda_qcd)/lambda_qcd),B);
    double A1=4.0/3;
    double base=A1/(2*beta1)*(H*log(H/B)-H+B);
    if (!nll) return base;
    double A2=67.0/9-PI*PI/3-10.0*nf/27+8.0/3*beta1*(euler_gamma-log(2.0));
    return base+A2/(4*beta1*beta1)*(H/B-1)
      -(A2/(4*beta1*beta1)-A1/(4*beta1)*log(exp(2*euler_gamma-1)/2))*log(H/B)
      +A1*beta2*H/(4*pow(beta1,3))*((log(2*H)+1)/H-(log(2*B)+1)/B)
      +A1*beta2/(8*pow(beta1,3))*(pow(log(2*H),2)-pow(log(2*B),2));
}
static double QuarkRG(double b,double t,double weight) {
    if (b<=0 || b*lambda_qcd>=1) throw runtime_error("RG radial domain");
    double scale=has_mu_min ? max(t,mu_min) : t;
    if (scale<=lambda_qcd) throw runtime_error("RG scale domain");
    double h0=log(1/(b*lambda_qcd)),ht=max(h0,log(scale/lambda_qcd));
    return weight*(log(ht/h0)/(2*beta1)+beta2/(4*pow(beta1,3))*((log(2*ht)+1)/ht-(log(2*h0)+1)/h0));
}
static double Threshold(double x) {
    if (x<0 || x>1 || threshold_c<0) throw runtime_error("Threshold domain");
    return pow(2,1+2*threshold_c)*tgamma(1.5+threshold_c)/(sqrt(PI)*tgamma(1+threshold_c))*pow(x*(1-x),threshold_c);
}
static double SudakovFactor(double s) {return exp(clamp(s,exponent_min,exponent_max));}
static double CappedExp(double s,double cap) {return exp(min(s,cap));}
