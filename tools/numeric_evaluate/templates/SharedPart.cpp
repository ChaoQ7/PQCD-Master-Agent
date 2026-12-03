// Public numerical functions. Values are generated from config_cpp.json.
#include <cmath>
#include <complex>
#include <algorithm>
#include <stdexcept>
#include <limits>
#include <vector>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_monte_vegas.h>
using namespace std;
using Complex = complex<double>;
constexpr double PI = 3.141592653589793238462643383279502884;
// @CONFIG@
static size_t callback_errors = 0;
#include "../../01数据库/普适函数/跑动耦合常数.cpp"
#include "../../01数据库/普适函数/Sudakov因子.cpp"
#include "../../01数据库/普适函数/硬核Bessel函数.cpp"
// @WILSON@
struct IntTask {
    double (*func)(double*,size_t,void*);
    const char* name;
    size_t dim;
    double res=0,err=0,chisq=0;
};
// Each task has independent real/imaginary VEGAS estimates. No shared covariance claimed.
static void run_tasks(vector<IntTask>& tasks) {
    for (auto& task:tasks) {
        gsl_rng* rng=gsl_rng_alloc(gsl_rng_mt19937);
        gsl_rng_set(rng,random_seed);
        vector<double> lo(task.dim,0.0),hi(task.dim,1.0);
        gsl_monte_function f={task.func,task.dim,nullptr};
        auto* state=gsl_monte_vegas_alloc(task.dim);
        gsl_monte_vegas_params params;
        gsl_monte_vegas_params_get(state,&params);params.iterations=1;
        gsl_monte_vegas_params_set(state,&params);
        for (int i=0;i<warmup;++i)
            gsl_monte_vegas_integrate(&f,lo.data(),hi.data(),task.dim,neval,rng,state,&task.res,&task.err);
        // Start a new production average while retaining the trained grid.
        gsl_monte_vegas_params_get(state,&params);params.stage=1;params.iterations=nitn;
        gsl_monte_vegas_params_set(state,&params);
        int rc=gsl_monte_vegas_integrate(&f,lo.data(),hi.data(),task.dim,neval,rng,state,&task.res,&task.err);
        task.chisq=gsl_monte_vegas_chisq(state);
        gsl_monte_vegas_free(state);gsl_rng_free(rng);
        if (rc || callback_errors || !isfinite(task.res) || !isfinite(task.err))
            throw runtime_error("VEGAS failed or nonfinite integrand; see callback error on stderr");
    }
}
