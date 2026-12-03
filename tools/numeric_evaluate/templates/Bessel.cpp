#include <climits>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <string>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_sf_bessel.h>
#include "amos.hpp"

namespace pqcd_special {
using C = std::complex<double>;
constexpr double pi = 3.141592653589793238462643383279502884;
enum Kind { I, K, J, Y, H1, H2 };

static bool finite(C z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
static double sinpi(double v) {
    const double r = std::remainder(v, 2.0), a = std::abs(r);
    return std::copysign(std::sin(pi * (a <= 0.5 ? a : 1-a)), r);
}
static double cospi(double v) {
    const double a = std::abs(std::remainder(v, 2.0));
    return a <= 0.5 ? std::sin(pi*(0.5-a)) : -std::sin(pi*(a-0.5));
}
static C phase(double v, double side) { return C(cospi(v), side * sinpi(v)); }

static double real_value(Kind kind, double v, double x) {
    gsl_sf_result value;
    int status;
    const bool integer = v == std::floor(v) && v <= INT_MAX;
    if (kind == I) {
        status = v == 0 ? gsl_sf_bessel_I0_e(x, &value)
                 : integer ? gsl_sf_bessel_In_e(static_cast<int>(v), x, &value)
                           : gsl_sf_bessel_Inu_e(v, x, &value);
    } else if (kind == K) {
        status = v == 0 ? gsl_sf_bessel_K0_e(x, &value)
                 : integer ? gsl_sf_bessel_Kn_e(static_cast<int>(v), x, &value)
                           : gsl_sf_bessel_Knu_e(v, x, &value);
    } else if (kind == J) {
        status = integer ? gsl_sf_bessel_Jn_e(static_cast<int>(v), x, &value)
                         : gsl_sf_bessel_Jnu_e(v, x, &value);
    } else {
        status = integer ? gsl_sf_bessel_Yn_e(static_cast<int>(v), x, &value)
                         : gsl_sf_bessel_Ynu_e(v, x, &value);
    }
    if ((status != GSL_SUCCESS && status != GSL_EUNDRFLW) || !std::isfinite(value.val))
        throw std::runtime_error("GSL Bessel evaluation: " + std::string(gsl_strerror(status)));
    return value.val;
}

static C amos_value(Kind kind, double v, C z) {
    C value;
    int error = 0;
    switch (kind) {
        case I: xsf::amos::besi(z, v, 1, 1, &value, &error); break;
        case K: xsf::amos::besk(z, v, 1, 1, &value, &error); break;
        case J: xsf::amos::besj(z, v, 1, 1, &value, &error); break;
        case Y: xsf::amos::besy(z, v, 1, 1, &value, &error); break;
        case H1: xsf::amos::besh(z, v, 1, 1, 1, &value, &error); break;
        case H2: xsf::amos::besh(z, v, 1, 2, 1, &value, &error); break;
    }
    if (error || !finite(value))
        throw std::runtime_error("AMOS Bessel evaluation failed (ierr=" + std::to_string(error) + ")");
    return value;
}

static C nonnegative(Kind kind, double v, C z) {
    if (z.imag() != 0) return amos_value(kind, v, z);
    if (z.real() < 0) {
        // AMOS does not distinguish both signed-zero sides of its branch cut.
        const double side = std::signbit(z.imag()) ? -1.0 : 1.0;
        const double x = -z.real();
        const C p = phase(v, side);
        if (kind == I || kind == J) return p * real_value(kind, v, x);
        if (kind == K)
            return std::conj(p) * real_value(K, v, x) - C(0, side*pi) * real_value(I, v, x);
        const C y = std::conj(p) * real_value(Y, v, x)
                    + C(0, side*2*cospi(v)) * real_value(J, v, x);
        if (kind == Y) return y;
        const C j = p * real_value(J, v, x);
        return j + C(0, kind == H1 ? 1 : -1) * y;
    }
    if (z.real() == 0) {
        if (kind == I || kind == J) return v == 0 ? C(1, 0) : C(0, 0);
        throw std::runtime_error("Singular Bessel K/Y/H argument at zero");
    }
    if (kind == H1 || kind == H2)
        return C(real_value(J, v, z.real()), (kind == H1 ? 1 : -1) * real_value(Y, v, z.real()));
    return C(real_value(kind, v, z.real()), 0);
}

static C evaluate_impl(Kind kind, double v, C z) {
    if (kind == K) return nonnegative(K, std::abs(v), z);
    if (v >= 0) return nonnegative(kind, v, z);
    const double a = -v;
    if (a == std::floor(a)) {
        const double parity = kind == I ? 1 : cospi(a);
        return parity * nonnegative(kind, a, z);
    }
    switch (kind) {
        case I: return nonnegative(I, a, z) + (2/pi)*sinpi(a)*nonnegative(K, a, z);
        case J: return (cospi(a) == 0 ? C(0,0) : cospi(a)*nonnegative(J, a, z)) - sinpi(a)*nonnegative(Y, a, z);
        case Y: return (cospi(a) == 0 ? C(0,0) : cospi(a)*nonnegative(Y, a, z)) + sinpi(a)*nonnegative(J, a, z);
        case H1: return phase(a, 1)*nonnegative(H1, a, z);
        case H2: return phase(a, -1)*nonnegative(H2, a, z);
        default: throw std::runtime_error("Unknown Bessel family");
    }
}
static C evaluate(Kind kind, double v, C z) {
    if (!std::isfinite(v) || !finite(z)) throw std::runtime_error("Nonfinite Bessel order/argument");
    const C value = evaluate_impl(kind,v,z);
    if (!finite(value)) throw std::runtime_error("Bessel reflection/continuation overflow");
    return value;
}
} // namespace pqcd_special

static double Heaviside(double x, double h=0.5) { return x>0 ? 1 : x<0 ? 0 : h; }
static std::complex<double> BesselI(double v, std::complex<double> z) { return pqcd_special::evaluate(pqcd_special::I,v,z); }
static std::complex<double> BesselK(double v, std::complex<double> z) { return pqcd_special::evaluate(pqcd_special::K,v,z); }
static std::complex<double> BesselJ(double v, std::complex<double> z) { return pqcd_special::evaluate(pqcd_special::J,v,z); }
static std::complex<double> BesselY(double v, std::complex<double> z) { return pqcd_special::evaluate(pqcd_special::Y,v,z); }
static std::complex<double> Hankel1(double v, std::complex<double> z) { return pqcd_special::evaluate(pqcd_special::H1,v,z); }
static std::complex<double> Hankel2(double v, std::complex<double> z) { return pqcd_special::evaluate(pqcd_special::H2,v,z); }
static std::complex<double> BoundaryValue(std::complex<double> value, double direction) {
    if (value.imag() == 0) value.imag(std::copysign(0.0,direction));
    return value;
}
static std::complex<double> BoundaryPower(std::complex<double> value, double exponent, double direction) {
    const auto z = BoundaryValue(value,direction);
    return exponent == 0.5 ? std::sqrt(z) : std::pow(z,exponent);
}
static std::complex<double> BesselArgument(std::complex<double> value) {
    return BoundaryValue(value,1.0);
}
