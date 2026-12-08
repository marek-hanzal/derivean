#pragma once

namespace derivean::simulation::elastoplasticShear {

struct ElastoplasticShearReadings {
    double totalDisplacementMeters;
    double shearStressPascals;
    double tangentialForceNewtons;
    double elasticEnergyJoules;
    double yieldDisplacementMeters;
};

} // namespace derivean::simulation::elastoplasticShear
