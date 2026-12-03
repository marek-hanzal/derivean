#pragma once

namespace derivean::petrology {

struct MeltHeat {
    double surfaceKelvin{}, coreKelvin{}, baseKelvin{}, exposureSeconds{};
};

struct MeltContact {
    double airKelvin{288}, windMps{}, rainMps{}, groundKelvin{288}, waterDepthM{}, iceDepthM{}, insulationM{};
};

struct MeltHeatResult {
    MeltHeat heat;
    double groundHeatJm2{}, iceMeltM{};
};

// A vertical lava column. Positive boundary fluxes remove enthalpy per square metre.
MeltHeatResult coolMelt(MeltHeat heat, double depthM, double solidusK, const MeltContact& contact, double dt);
double meltEnthalpy(double kelvin, double solidusK);
double temperatureOfMelt(double joulesPerKg, double solidusK);
double meltSkinDepth(double depthM);
double meltCrustDepth(double seconds);

} // namespace derivean::petrology
