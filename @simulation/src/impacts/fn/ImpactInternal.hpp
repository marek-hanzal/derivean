#pragma once

#include "geometry/type/Vec3.hpp"
#include "impacts/type/Impacts.hpp"

#include <algorithm>

namespace derivean::impacts {

inline double smooth01(double e0, double e1, double x) {
    if (e1 == e0) return x >= e1 ? 1.0 : 0.0;
    const double t = std::clamp((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

inline double dSmooth01(double e0, double e1, double x) {
    if (e1 == e0) return 0.0;
    const double t = (x - e0) / (e1 - e0);
    if (t <= 0.0 || t >= 1.0) return 0.0;
    return 6.0 * t * (1.0 - t) / (e1 - e0);
}

inline geometry::Vec3 projectTangent(geometry::Vec3 v, geometry::Vec3 u) {
    const geometry::Vec3 t = v - u * dot(v, u);
    const double l = length(t);
    return l > 1e-12 ? (t * (1.0 / l)) : geometry::Vec3{};
}

inline constexpr double TerrMeanBias = -0.14609186220737017;

struct CraterProfileSample {
    double h{};
    double dhdrho{};
    double dhdphi{};
};

double computeOuterBalancingHeight(const ImpactCrater& c, double R, double f,
                                   double depth, double peakH, double ringH,
                                   double obliq, bool hasFlightAxis);

CraterProfileSample evaluateInnerCraterProfile(
    const ImpactCrater& c, double R, double rhoEff, double f,
    double depth, double terrDepth, double rimH, double dRimDphi,
    double peakH, double ringH, double butterfly, double reachEnv,
    bool hasFlightAxis, double cosPhi, double planetAgeYears,
    ImpactRelief& out);

CraterProfileSample evaluateOuterEjectaProfile(
    const ImpactCrater& c, double R, double rhoEff, double f,
    double depth, double peakH, double ringH, double obliq,
    bool hasFlightAxis, double butterfly, double dButterflyDphi, double reachEnv,
    ImpactRelief& out);

} // namespace derivean::impacts
