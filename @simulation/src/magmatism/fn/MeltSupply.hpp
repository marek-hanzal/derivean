#pragma once

#include "mantle/fn/MantleMelting.hpp"
#include "planet/type/Planet.hpp"

namespace derivean::magmatism {

struct MeltSupply {
    tectonics::MagmaticStock magma;
    double arcVolume{};
    double waterSourceVolume{};   // m³ basalt equivalent weighted by batch water extraction
    double carbonSourceVolume{};  // m³ basalt equivalent weighted by batch carbon extraction
    double buoyantVolume{};       // m³ basalt equivalent from active thermal ascent
    double buoyantEnthalpy{};     // J enthalpy carried specifically by the buoyant plume stream
    double buoyantWaterSource{};  // m³ water source volume carried specifically by the plume stream
    double buoyantCarbonSource{}; // m³ carbon source volume carried specifically by the plume stream
    double ridgeOpenVolume{};     // m³ basalt equivalent from localized axial ridge opening
    double ridgeOpenRoofM{};      // m axial melting roof depth (max of Moho load and conductive lid)
    double ridgeDikeRoofM{};      // m axial brittle dike roof above the spreading-axis magma lens
    double arcDissolvedWaterM3{}; // m³ slab-derived H2O dissolved in primary hydrous arc melt
};

double mantleBasaltFraction(const planet::Planet& planet);
MeltSupply mantleMeltSupply(const planet::Planet& planet, int cell, tectonics::ArcSupply arc, double dtYears,
                            const mantle::MantleWaterSliceLookup* waterLookup = nullptr,
                            double externalBasaltFraction = -1.0);

} // namespace derivean::magmatism
