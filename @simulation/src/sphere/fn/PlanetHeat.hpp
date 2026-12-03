#pragma once

#include "sphere/constant/Mantle.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <array>

namespace derivean::sim {

inline constexpr double PrimordialSolidusK = 1500.0;
inline constexpr double PrimordialLiquidusK = 2000.0;
inline constexpr double SilicateFusionJkg = 4.0e5; // Lebrun et al. (2013), Table 1
inline constexpr double SilicateHeatCapacity = 1000.0; // J/(kg K), Lebrun et al. (2013)
inline constexpr double SilicateConductivity = 3.138;   // W/(m K), oceanic lithosphere thermal conductivity (Parsons & Sclater 1977; Stein & Stein 1992)
inline constexpr double SilicateExpansion = 1.5e-5;     // 1/K, effective depth average
inline constexpr double SilicateSolidusDepthSlope = 4450.0 / 3.0e6; // K/m, Nikolaou et al. (2019), Eq. A6
inline constexpr double SilicateDensity = 4000.0;  // kg/m³, effective bulk whole-mantle density (shallow lid uses MantleDensity = 3300)

struct PlanetHeatFlux {
    double absorbed;   // W/m², stellar shortwave
    double outgoing;   // W/m², longwave to space
    double mantle;     // W/m², upwards across the interior boundary
    double radiogenic; // W/m², total interior heat input (BSE radiogenics + CMB cooling)
    double conductive; // W/m² across the conductive lid, excluding heat pipes
    double mantleBoundaryM; // m equivalent thermal boundary-layer thickness below the lid
};

struct PlanetHeatContext {
    static constexpr size_t AlbedoBins = 16;
    std::array<double, AlbedoBins> oceanShare{};
    std::array<double, AlbedoBins> basaltShare{};
    std::array<double, AlbedoBins> felsicShare{};
    std::array<double, AlbedoBins> magmaShare{};
    double freezeK{271.35};
    double crustalRadShare{};
    double mobileLidShare{1.0};
    double peakMantleAnomaly{};
};

struct LidConductance;
struct PlanetClouds;

PlanetHeatContext planetHeatContext(const SpherePlanet& planet);
double mobileLidShareFor(const SpherePlanet& planet);
void initializePlanetHeat(SpherePlanet& planet);
PlanetHeatFlux stepPlanetHeat(SpherePlanet& planet, double midAge, double seconds,
                              const LidConductance& lid, const PlanetHeatContext* context = nullptr,
                              const PlanetClouds* initialClouds = nullptr,
                              PlanetClouds* initialCloudsOut = nullptr);
double mantleSolidFraction(double potentialKelvin); // 1 - shallow melt convection lock-up transition
double mantleEnthalpyJm2(double potentialKelvin);
double mantlePotentialFromEnthalpy(double enthalpyJm2);
double coreEnthalpyJm2(double coreCmbKelvin);
double innerCoreRadiusForKelvin(double coreCmbKelvin);
double mantleMeltMassKgM2(double potentialKelvin);
double mantleSolidMassKgM2(double potentialKelvin);
double mantleSolidViscosityRatio(double potentialKelvin); // relative to the reference mantle potential temperature
double mantleConvectionSpeed(double potentialKelvin, double surfaceKelvin); // coherent solid-mantle flow in m/yr
double mantleBoundaryDepth(double potentialKelvin, double surfaceKelvin, double mobileShare = 1.0); // m below the conductive lid
double surfaceEnthalpyJm2(const SpherePlanet& planet);
double planetTropopauseKelvin(const SpherePlanet& planet);
void updateSurfaceBoilingPoint(SpherePlanet& planet);

} // namespace derivean::sim
