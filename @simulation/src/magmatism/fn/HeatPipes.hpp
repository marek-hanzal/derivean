#pragma once

#include "magmatism/type/ProvinceEruption.hpp"
#include "magmatism/type/VolcanicFeed.hpp"
#include "tectonics/type/TectonicsContext.hpp"

#include <span>
#include <vector>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }
namespace derivean::mantle {
struct MantleInterpolation;
struct MantleState;
} // namespace derivean::mantle
namespace derivean::ocean { struct OceanState; }
namespace derivean::rheology { struct LidState; }
namespace derivean::tectonics {
struct CrustState;
struct TectonicsState;
} // namespace derivean::tectonics

namespace derivean::magmatism {

struct HeatPipeCarbonDelta {
    double mantleDrawnMol{};
    double atmosphereAddedMol{};
    double returnedToMantleMol{};
};

struct HeatPipeResult {
    bool executed{false};
    HeatPipeCarbonDelta carbon;
    double heatPipeFlux{};
    double magmaExtractionFlux{};
    double volcanicExtrusionKgM2s{};
    double ridgeMagmaKm3Yr{};
    double arcMagmaKm3Yr{};
    double plumeMagmaKm3Yr{};
};

struct HeatPipesContext {
    const grid::IcoGrid& grid;
    tectonics::CrustState& crust;
    const rheology::LidState& lid;
    tectonics::TectonicsState& tectonics;
    const mantle::MantleState& mantle;
    std::span<const mantle::MantleInterpolation> mantleCellSamples;
    ocean::OceanState& ocean;
    std::span<const float> elevation;
    std::vector<double>& freshwaterCellM3;
    std::span<const double> freshwaterLevel;
    double& freshwaterVolume;
    std::span<const float> mantleTemp;
    std::vector<VolcanicFeed>& volcanicFeed;
    double ageYears{};
    double surfaceKelvin{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    double surfacePressurePa{};
    double boilingKelvin{};
    double lithosphereM{};
    double mantleHeatFlux{};
    double cmbHeatFlux{};
    bool magmaOceanClosed{};
    double initialBasalt{};
    double& interiorBasalt;
    double& interiorFelsic;
    double& felsicFromBasalt;
    double& differentiated;
    double& erupted;
    tectonics::WaterLedgerView water;
    double mantleCarbonMol{};
};

// Move mantle melt into hot crust and return the energy and carbon deltas exchanged
// by both the mantle and the surface over the interval. If `outEruptions` is provided,
// province-scale volcanic pulses are appended there for the composition root to record.
HeatPipeResult stepHeatPipes(const HeatPipesContext& ctx, double dtYears, core::Workers* workers = nullptr,
                             std::vector<ProvinceEruptionPulse>* outEruptions = nullptr);

// Total dissolved CO₂ currently stored across all crustal magmatic stocks (mol).
double magmaticCrustCarbonMol(const tectonics::CrustState& crust);

} // namespace derivean::magmatism
