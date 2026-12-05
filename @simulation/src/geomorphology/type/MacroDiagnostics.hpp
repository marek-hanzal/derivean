#pragma once

#include "geomorphology/fn/Hypsometry.hpp"
#include "grid/type/IcoGrid.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "mantle/type/MantleState.hpp"
#include "ocean/type/OceanState.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace derivean::geomorphology {

// Read-only inputs for emergent planetary macro-geomorphology diagnostics (Issue #45).
struct MacroDiagInput {
    const grid::IcoGrid* grid{};
    const tectonics::CrustState& crust;
    const rheology::LidState& lid;
    const tectonics::TectonicsState& tectonics;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    std::span<const double> freshwaterLevel{};
    const mantle::MantleState* mantle{};
    double lithosphereM{};
    double ageYears{};
    double mantlePotentialKelvin{};
    double surfaceKelvin{};
    double co2Bar{};
    double ridgeMagmaKm3Yr{};
    double arcMagmaKm3Yr{};
    double plumeMagmaKm3Yr{};
    int activeVentCount{};
    int dryVentCount{};
    int seismicSiteCount{};
    double lastForceError{};
    bool lastSolveConverged{true};
    double rockBudgetErr{};
    double waterBudgetErr{};
    double carbonBudgetErr{};
    double calciumBudgetErr{};
    // Optional step-trace telemetry populated during multi-step audits.
    uint64_t maxCrustSubsteps{};
    uint64_t totalCrustSubsteps{};
    double maxStepWallSec{};
    double peakStepPlateSpeedCmYr{};
    double peakStepDivDt{};
};

// Connected mountain-belt geometry, structural basin/regime shares, and multi-scale relief sensors.
struct OrogenBasinDiag {
    double largestContiguousLandShare{}; // fraction of planet area in the largest connected subaerial land cluster
    int largestContiguousLandCells{};    // Voronoi cell count of the largest connected subaerial land cluster
    int orogenBeltCount{};           // connected land components >= 1000 m above sea level
    double orogenCellShare{};        // fraction of land area in >= 1000 m belts
    double maxBeltLengthKm{};        // great-circle span of largest connected mountain belt
    double meanBeltWidthKm{};        // area / length width estimate of largest belt (km)
    double maxBeltAspectRatio{};     // length / width of largest belt
    double maxBeltPeakM{};           // highest peak inside connected belts
    // Land-area fractions by StructuralFabric regime / boundary provenance (#43, #48).
    double forelandShare{};
    double riftShare{};
    double pullApartShare{};
    double sutureShare{};
    double volcanicArcShare{};
    double stableInteriorShare{};
    // Multi-scale relief & grid-artifact sensors (1-ring ~223 km, 2-ring ~446 km on L5).
    double localReliefP50M{};
    double localReliefP95M{};
    double regionalReliefP50M{};
    double regionalReliefP95M{};
    double max1CellSpikeM{};
    double p95SpikeM{};
    double nyquist2CellPct{};
};

// Crustal bimodality, plate-tectonic metrics, correlations, mantle spectrum, and local extrema.
struct TectonicCrustDiag {
    // Bimodal elevation distribution (250 m bins; Cogley 1984 / ETOPO1).
    double oceanModeM{};
    double landModeM{};
    double bimodalPeakSeparationM{};
    bool isBimodal{false};
    // Plate tectonics (Tackley 2000 plateness P1; Hager & O'Connell 1981 toroidal/poloidal).
    double platenessP1{};
    double deformingAreaShare{};     // fraction of planet with strainRate > 1e-15 s^-1
    double toroidalPoloidalRatio{};
    double rmsPlateSpeedCmYr{};
    double maxPlateSpeedCmYr{};
    double rmsMantleSpeedCmYr{};
    // Oceanic age-depth subsidence (Parsons & Sclater 1977; Stein & Stein 1992).
    double oceanAgeQ10Myr{};
    double oceanAgeMedianMyr{};
    double oceanAgeP95Myr{};
    double oceanAgeMaxMyr{};
    double oceanAgeDepthCorr{};      // Pearson r between sqrt(age) and ocean elevation (negative on Earth)
    // Structural correlations.
    double topoConvergenceCorr{};    // Pearson r between land elevation and -divergence
    double topoLoadCorr{};           // Pearson r between elevation and felsic thickness
    // Bimodal crust.
    double contAreaShare{};          // fraction of planet with felsic >= 8 km
    double contMeanFelsicKm{};
    double oceanMeanBasaltKm{};
    double contMeanDensityKgM3{};
    double oceanMeanDensityKgM3{};
    // Mantle spherical harmonic temperature power (l = 1 vs l = 2..6).
    double mantlePowerL1Share{};
    double mantlePowerL2to6Share{};
    double mantleL1ToL26Ratio{};
    // Activity fluxes & solver health.
    int underthrustCount{};
    double ridgeMagmaKm3Yr{};
    double arcMagmaKm3Yr{};
    double plumeMagmaKm3Yr{};
    int activeVentCount{};
    int dryVentCount{};
    int seismicSiteCount{};
    double lastForceError{};
    bool lastSolveConverged{true};
    // Per-cell local pileup & flux guardrails (global conservation alone misses local spikes).
    double maxCellFelsicKm{};
    double maxCellBasaltKm{};
    double maxCellSedimentKm{};
    double maxCellMagmaKm{};
    double maxLocalDivRatePerYr{};
};

// Complete emergent planetary macro-geomorphology diagnostic snapshot.
struct MacroDiagnostics {
    Hypsometry hypsometry;
    OrogenBasinDiag orogens;
    TectonicCrustDiag tectonics;
    double ageYears{};
    double mantlePotentialKelvin{};
    double surfaceKelvin{};
    double co2Bar{};
    double rockBudgetErr{};
    double waterBudgetErr{};
    double carbonBudgetErr{};
    double calciumBudgetErr{};
    uint64_t maxCrustSubsteps{};
    uint64_t totalCrustSubsteps{};
    double maxStepWallSec{};
    double peakStepPlateSpeedCmYr{};
    double peakStepDivDt{};
};

enum class MacroGateProfile : uint8_t {
    Genesis100Myr,   // Dead-tectonics / zero-genesis gate on early ~100 Myr evolution
    RunawayCost,     // Velocity spike / CFL substep explosion / local pileup gate
    MatureEarth,     // Mature Gyr Earth-like macro-geomorphology envelope (~223 km ETOPO1 reference)
};

struct MacroGateResult {
    bool passed{true};
    std::vector<std::string> failures;
};

} // namespace derivean::geomorphology
