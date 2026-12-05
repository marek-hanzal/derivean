#pragma once

#include <cstddef>
#include <memory>
#include <span>
#include <vector>

namespace derivean::grid { struct IcoGrid; struct TriangleSample; }
namespace derivean::mantle { struct MantleInterpolation; struct MantleState; }
namespace derivean::ocean { struct OceanState; }
namespace derivean::rheology { struct LidState; }

namespace derivean::tectonics {

struct CrustState;
struct CrustTransportGeometry;
struct SurfaceExchange;
struct TectonicsState;

struct WaterLedgerView {
    double& surfaceWater;
    double& boundWater;
    double& slabWater;
    double& trappedWater;
    double& dissolvedWater;
    double& magmaticWater;
};

struct SubductionCarbonStep {
    double shallowRemovedMol{};
    double sinkingFraction{};
    double drainedFraction{};
    double arcDissolvedMol{};
    double reattachedMol{};
    double arrivingMol{};
    double detachedMol{};
    bool useFallbackReturn{};
};

// Narrow typed carbon & pressure reservoir slice updated synchronously after each subduction
// substep so the next substep immediately observes updated carbonateMol & surfacePressurePa
// without exposing mutable Planet or type-erased void* callbacks to tectonics.
struct SlabCarbonLedger {
    double* carbonateMol{nullptr};
    double* slabMol{nullptr};
    double* mantleMol{nullptr};
    double* reactiveSeafloorCaMol{nullptr};
    double* silicateCalciumMol{nullptr};
    double* co2Bar{nullptr};
    double oxygenBar{};
    double vaporWaterM3{};
    double* surfacePressurePa{nullptr};
    double* boilingKelvin{nullptr};
    double* deferredOutgasMol{nullptr};
    std::vector<double>* reactiveSeafloorCaCellMol{nullptr};
};

using SlabCarbonStepFn = void (*)(const SlabCarbonLedger&, const SubductionCarbonStep&, std::span<const double>);

struct ColumnLoadView {
    const grid::IcoGrid& grid;
    const CrustState& crust;
    const rheology::LidState& lid;
    const ocean::OceanState& ocean;
    std::span<const float> elevation;
    std::span<const double> freshwaterCellM3;
    std::span<const double> freshwaterLevel;
    std::span<const float> mantleTemp;
    double surfaceKelvin{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    double surfacePressurePa{};
    double lithosphereM{};
    double ageYears{};
};

struct LidStepView {
    const grid::IcoGrid& grid;
    rheology::LidState& lid;
    CrustState& crust;
    TectonicsState& tectonics;
    bool magmaOceanClosed{};
};

struct CrustTransportContext {
    const std::shared_ptr<const grid::IcoGrid>& grid;
    std::shared_ptr<const CrustTransportGeometry>& crustTransport;
    CrustState& crust;
    rheology::LidState& lid;
    TectonicsState& tectonics;
    std::span<SurfaceExchange> landformExchange{};
    std::vector<double>* reactiveSeafloorCaCellMol{nullptr};
};

struct CrustWaterStepContext {
    const grid::IcoGrid& grid;
    CrustState& crust;
    const rheology::LidState& lid;
    const TectonicsState& tectonics;
    ocean::OceanState& ocean;
    std::span<const float> elevation;
    std::vector<double>& freshwaterCellM3;
    std::span<const double> freshwaterLevel;
    double& freshwaterVolume;
    std::span<const float> mantleTemp;
    double surfaceKelvin{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    double surfacePressurePa{};
    double boilingKelvin{};
    double lithosphereM{};
    WaterLedgerView water;
};

struct RemeltCrustContext {
    const grid::IcoGrid& grid;
    CrustState& crust;
    const rheology::LidState& lid;
    TectonicsState& tectonics;
    double lithosphereM{};
    double& interiorBasalt;
    double& interiorFelsic;
    WaterLedgerView water;
};

struct CrustExchangeInput {
    const grid::IcoGrid& grid;
    CrustState& crust;
    rheology::LidState& lid;
    TectonicsState& tectonics;
    ocean::OceanState& ocean;
    std::span<const float> elevation;
    std::vector<double>& freshwaterCellM3;
    std::span<const double> freshwaterLevel;
    double& freshwaterVolume;
    std::span<const float> mantleTemp;
    double ageYears{};
    double surfaceKelvin{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    double surfacePressurePa{};
    double boilingKelvin{};
    double& lithosphereM;
    double& interiorBasalt;
    WaterLedgerView water;
};

struct CrustGeothermInput {
    const grid::IcoGrid* grid{};
    CrustState& crust;
    const rheology::LidState& lid;
    std::span<const float> temperature;
    std::span<const float> mantleTemp;
    double surfaceKelvin{};
    double mantlePotentialKelvin{};
    double lithosphereM{};
    double radiogenicHeat{};
};

struct SlabForcingContext {
    const grid::IcoGrid& grid;
    const CrustState& crust;
    const rheology::LidState& lid;
    TectonicsState& tectonics;
    std::span<const float> mantleTemp;
    double ageYears{};
    double surfaceKelvin{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    double lithosphereM{};
};

struct SubductionContext {
    const std::shared_ptr<const grid::IcoGrid>& grid;
    CrustState& crust;
    rheology::LidState& lid;
    TectonicsState& tectonics;
    const mantle::MantleState& mantle;
    std::span<const mantle::MantleInterpolation> mantleCellSamples;
    ocean::OceanState& ocean;
    std::span<const float> elevation;
    std::vector<double>& freshwaterCellM3;
    std::span<const double> freshwaterLevel;
    double& freshwaterVolume;
    std::span<const float> mantleTemp;
    double ageYears{};
    double surfaceKelvin{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    const double& surfacePressurePa;
    double& lithosphereM;
    bool magmaOceanClosed{};
    double& interiorFelsic;
    double& interiorBasalt;
    WaterLedgerView water;
    SlabCarbonLedger slabCarbon{};
    SlabCarbonStepFn applySlabCarbon{nullptr};
};

struct MantleFeedbackInput {
    const grid::IcoGrid* grid{};
    const CrustState& crust;
    const rheology::LidState& lid;
    const TectonicsState& tectonics;
    const mantle::MantleState& mantle;
    std::span<const grid::TriangleSample> mantleSurfaceSamples;
    double ageYears{};
    double surfaceKelvin{};
    double mantlePotentialKelvin{};
    double lithosphereM{};
};

struct TectonicsContext {
    const std::shared_ptr<const grid::IcoGrid>& grid;
    std::shared_ptr<const CrustTransportGeometry>& crustTransport;
    CrustState& crust;
    rheology::LidState& lid;
    TectonicsState& tectonics;
    const mantle::MantleState& mantle;
    std::span<const mantle::MantleInterpolation> mantleCellSamples;
    ocean::OceanState& ocean;
    std::span<const float> elevation;
    std::vector<double>& freshwaterCellM3;
    std::span<const double> freshwaterLevel;
    double& freshwaterVolume;
    std::span<SurfaceExchange> landformExchange;
    std::span<float> mantleTemp;
    double ageYears{};
    double surfaceKelvin{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    const double& surfacePressurePa;
    const double& boilingKelvin;
    double& lithosphereM;
    bool magmaOceanClosed{};
    double& interiorFelsic;
    double& interiorBasalt;
    WaterLedgerView water;
    SlabCarbonLedger slabCarbon{};
    SlabCarbonStepFn applySlabCarbon{nullptr};
};

} // namespace derivean::tectonics
