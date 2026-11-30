#pragma once

#include <vector>

namespace derivean::sim {

class Workers;
struct SpherePlanet;

struct LidConductance {
    struct Band {
        double depthM;
        double areaShare;
    };
    std::vector<Band> bands;

    // Area-weighted column conductance before multiplying by conductivity.
    double inverseMetres(double boundaryDepthM) const;
};

LidConductance lidConductance(const SpherePlanet& planet, Workers* workers = nullptr);

} // namespace derivean::sim
