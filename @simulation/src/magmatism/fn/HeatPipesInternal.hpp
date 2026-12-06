#pragma once

#include "magmatism/fn/HeatPipes.hpp"
#include "magmatism/fn/MeltSupply.hpp"
#include "magmatism/type/ProvinceEruption.hpp"
#include "petrology/fn/DikeAscent.hpp"
#include "tectonics/type/CrustAlteration.hpp"
#include "tectonics/type/MagmaticCrust.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::mantle {
struct PlumeSample;
} // namespace derivean::mantle

namespace derivean::core {
class Workers;
} // namespace derivean::core

namespace derivean::magmatism {

// Active mid-ocean ridge / volcanic-arc axial neovolcanic dike-injection zone width
// (1–2 km observed axial zone; Macdonald 1982; Perfit & Chadwick 1998, credits/planet.md),
// keeping axial flux per unit strike length independent of mesh spacing and time-step size.
inline constexpr double NeovolcanicBeltWidthM = 1'500.0;
// Anhydrous dacitic/rhyolitic melt density at ~950 °C (Bottinga & Weill 1970 Table 3;
// Lange & Carmichael 1987 Table 5, credits/planet.md).
inline constexpr double SilicicLiquidDensityKgM3 = 2380.0;
// Silicate melt thermal expansion (Lange & Carmichael 1987; Marsh 1989) and roof
// solidification-front crystal-mush viscosities (Marsh 1989; Giordano et al. 2008; Costa et al. 2009).
inline constexpr double MagmaThermalExpansion = 5.0e-5;     // K^-1
inline constexpr double BasaltMushViscosityPaS = 1.0e11;    // Pa s, basaltic roof crystal-mush zone
inline constexpr double FelsicMushViscosityPaS = 1.0e13;    // Pa s, silicic/granitic roof crystal-mush zone
// Lister (1974, Table 1 & §4) submarine thermal-contraction cracking front advance speed (~10 m/yr).
inline constexpr double HydrothermalCrackSpeedMps = 3.0e-7; // m/s

struct MeltTransfer {
    double heatAtSurface{};
    double heatToMantle{};
    double volumeToMantle{};
    double felsicToMantle{};
    double felsicMade{};
    double waterMelted{};
    double waterCrystallized{};
    double waterExsolved{};
    double waterToMantle{};
    double waterInMagma{};
    double carbonExsolved{};
    double carbonToMantle{};
    double carbonInMagma{};
    double ridgeVolume{};
    double arcVolume{};
    double plumeVolume{};
    bool molten{};
};

struct ActiveVolcanicCell {
    int32_t cell{-1};
    uint64_t plumeId{};
    double plumeVolumeM3{};
    double plumeEnthalpyJ{};
    double silicicVolumeM3{};
    double silicicEnthalpyJ{};
};

struct ArcWaterReceipts {
    std::vector<double> fromFresh;
    std::vector<double> fromLocalMarine;
    std::vector<double> fromRemoteMarine;
    std::vector<double> remoteMarineDebited;
    double totalRemoteDebited{};
};

struct HeatPipesWorkspace {
    std::vector<tectonics::ArcSupply> fundedArc;
    std::vector<MeltSupply> arrival, demand;
    std::vector<double> preArcWater, arcWaterAbsorbed, waterAtVent, blockErupted;
    ArcWaterReceipts arcReceipts;
    std::vector<MeltTransfer> transfers;
    std::vector<std::vector<ActiveVolcanicCell>> blockActive;
};

struct StreamExtrusionResult {
    double ridgeExtrusiveVol{};
    double arcExtrusiveVol{};
    double bgExtrusiveVol{};
};

struct ArcFractionationOutput {
    tectonics::MagmaticStock maficIntrusive;
    tectonics::MagmaticStock arcFelsicIncoming;
    double earlyMaficCumulate{};
    double earlyMaficCumulateEnthalpy{};
};

double magmaChamberNusselt(double densityKgM3, double deltaTK, double thicknessM, double viscosityPaS);
std::size_t buildColumnRoof(double roofM, double sedM, double felsicM, double basaltM,
                            double surfaceKelvin, double lidBaseKelvin,
                            std::array<petrology::DikeRoofLayer, 4>& layers);
tectonics::MagmaticStock coolStock(tectonics::MagmaticStock& stock, const tectonics::MagmaticStock& incoming,
                                   double depth, double surfaceKelvin, double seconds,
                                   double solidus, double quenchFactor = 1.0);
double exsolveWater(tectonics::MagmaticStock& melt, tectonics::MagmaticStock& crystals,
                    double pressure, double density, double partition, bool silicic = false);
double exsolveCarbon(tectonics::MagmaticStock& melt, double pressurePa, double densityKgM3);
tectonics::MagmaticStock remeltBasalt(const tectonics::MagmaticStock& cooling, double layerVolume, double surfaceKelvin);

double absorbArcSlabWater(const HeatPipesContext& ctx, std::span<const tectonics::ArcSupply> arc,
                          int cellsPerBlock, int blocks, core::Workers* workers,
                          std::vector<double>& preArcWater, ArcWaterReceipts& receipts);

double reconcileArcSlabWater(const HeatPipesContext& ctx, std::span<const MeltSupply> arrival,
                             double fraction, std::span<const double> preArcWater,
                             const ArcWaterReceipts& receipts, int cellsPerBlock, int blocks,
                             core::Workers* workers, std::vector<double>& arcWaterAbsorbed);

StreamExtrusionResult computeStreamExtrusion(
    const HeatPipesContext& ctx, int cell, const MeltSupply& supply, const mantle::PlumeSample& plumeHit,
    double volume, double enthalpy, double ridgeOpenPart, double arcPart, double bgPart,
    double ridgeMantleWater, double arcTotalWater, double arcSlabWater, double bgMantleWater,
    double area, double depth, double seconds, double localSurface, double surfacePressure,
    double sedM, double felsicM, double basaltM, double felsicCover, double sedimentCover);

ArcFractionationOutput fractionateArcIntrusive(
    const HeatPipesContext& ctx, int cell, const tectonics::MagmaticStock& intrusive,
    double arcIntrusiveVol, double arcIntrusiveSlabWater, double arcIntrusiveWater,
    double surfacePressure, double coverMass, double area, double localSurface,
    tectonics::CrustAlteration* alteration, MeltTransfer& transfer);

MeltSupply collectAndScaleMeltDemand(const HeatPipesContext& ctx,
                                     std::span<const tectonics::ArcSupply> arc,
                                     double dtYears, double seconds, double planetArea,
                                     int cellsPerBlock, int blocks, core::Workers* workers,
                                     bool canExtract, HeatPipesWorkspace& ws);

void drainSubLidMagma(tectonics::MagmaticCrust& hot, double area, double depth, MeltTransfer& transfer);

void exsolveAndCommitCellMagma(
    const HeatPipesContext& ctx, int cell, tectonics::MagmaticCrust& hot,
    tectonics::MagmaticStock& crystallizedIntrusion, tectonics::MagmaticStock& crystallizedLava,
    tectonics::MagmaticStock& crystallizedFelsic, double earlyMaficCumulate,
    const tectonics::MagmaticStock& basalMelt, double reactionConductedHeat,
    double area, double basaltTop, double basaltBottom, double contact,
    double felsicMeltDepth, double felsicBottom, double emplacementDepth,
    double coverMass, double felsicCover, double sedimentCover, double surfacePressure,
    tectonics::CrustAlteration* alteration, MeltTransfer& transfer, std::vector<double>& waterAtVent);

void recordUnderplateThermalAnomaly(
    const HeatPipesContext& ctx, int cell, double area, double depth,
    double localSurface, double mantleAnomalyK, double intrusiveCrystVol,
    double intrusiveReleasedEnthalpyJ, double maficVolBefore,
    double remainingIntrusionVol, const tectonics::CrustAlteration* alteration);

void emplaceHeatPipesBlock(const HeatPipesContext& ctx, int begin, int end,
                           std::span<const MeltSupply> arrival, std::span<const double> arcWaterAbsorbed,
                           double fraction, double waterPerSourceVolume, double carbonPerSourceVolume,
                           double dtYears, double seconds, double diffusionDepth,
                           MeltTransfer& transfer, std::vector<double>& waterAtVent,
                           double& localErupted, std::vector<ActiveVolcanicCell>& localActive);

void recordVolcanicEdificeFootprint(
    const HeatPipesContext& ctx,
    std::span<const std::vector<ActiveVolcanicCell>> blockActive);

std::vector<ProvinceEruptionPulse> clusterVolcanicProvinces(
    const HeatPipesContext& ctx, double dtYears,
    std::span<const std::vector<ActiveVolcanicCell>> blockActive);

} // namespace derivean::magmatism
