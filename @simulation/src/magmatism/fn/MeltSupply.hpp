#pragma once

#include "mantle/fn/MantleMelting.hpp"
#include "tectonics/type/MagmaticCrust.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <cstdint>
#include <span>

namespace derivean::grid { struct IcoGrid; }
namespace derivean::mantle {
struct MantleInterpolation;
struct MantleState;
} // namespace derivean::mantle
namespace derivean::ocean { struct OceanState; }
namespace derivean::rheology { struct LidState; }
namespace derivean::tectonics { struct CrustState; }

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
    uint64_t plumeId{};           // dominant discrete plume conduit ID sampled at this cell (0 if none)
    double plumeExcessK{};        // K sampled discrete plume thermal excess at this cell
};

struct MeltSupplyContext {
    const grid::IcoGrid& grid;
    const tectonics::CrustState& crust;
    const rheology::LidState& lid;
    const tectonics::TectonicsState& tectonics;
    const mantle::MantleState& mantle;
    std::span<const mantle::MantleInterpolation> mantleCellSamples;
    const ocean::OceanState& ocean;
    std::span<const float> elevation;
    std::span<const double> freshwaterCellM3;
    std::span<const double> freshwaterLevel;
    double surfaceKelvin{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    double surfacePressurePa{};
    double initialBasalt{};
    double interiorBasalt{};
    double trappedWater{};
};

double mantleBasaltFraction(double initialBasalt, double interiorBasalt, double mantlePotentialKelvin);
MeltSupply mantleMeltSupply(const MeltSupplyContext& ctx, int cell, tectonics::ArcSupply arc, double dtYears,
                            const mantle::MantleWaterSliceLookup* waterLookup = nullptr,
                            double externalBasaltFraction = -1.0);

} // namespace derivean::magmatism
