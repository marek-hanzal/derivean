#pragma once

#include "geometry/fn/TangentAnchor.hpp"
#include "material/constant/Materials.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::volcanism {

inline constexpr double VolcanicFlowCellM = 96.0;
inline constexpr int VolcanicFlowHalfCells = 256;

enum class VolcanicFlowKind : uint8_t { Lava, Pyroclastic };

struct VolcanicDepositSample {
    double lavaM{}, pyroclastM{};
    double alterationDepthM{}; // filled for the original material by sampleSphereTerrain
    double contactSeconds{}, contactTemperatureK{}, contactBaseM{}, ambientKelvin{288.0};
    double iceMeltM{};
    material::Material surfaceMaterial{material::Material::Air};
    material::Material lavaMaterial{material::Material::Air};
    material::Material pyroclastMaterial{material::Material::Air};
    double lavaSilicaMassFraction{};
};

struct VolcanicDepositCell {
    float lavaM{}, pyroclastM{}, contactSeconds{}, heatingSeconds{}, peakContactK{}, contactBaseM{};
    float ambientKelvin{288.0f};
    material::Material surfaceMaterial{material::Material::Air};
    material::Material lavaMaterial{material::Material::Air};
    material::Material pyroclastMaterial{material::Material::Air};
    material::Material substrateMaterial{material::Material::Soil};
    float lavaSilicaMassFraction{};
    double lastLayerSeconds{};
    float iceMeltM{};
};

struct VolcanicDepositPage {
    std::array<VolcanicDepositCell, 64> cells;
};

struct VolcanicDepositRegion {
    geometry::TangentAnchor anchor;
    std::unordered_map<uint32_t, std::shared_ptr<VolcanicDepositPage>> pages;
};

struct VolcanicDepositSnapshot {
    std::vector<std::shared_ptr<VolcanicDepositRegion>> regions;
    uint64_t revision{};
};

struct VolcanicFlowPatch {
    geometry::Vec3 unitDir;
    double radiusM{};
};

struct VolcanicFlowSample {
    geometry::Vec3 unitDir;
    double floorAltitudeM{}, depthM{}, radiusM{}, temperatureK{}, opticalDepth{};
    geometry::Vec3 velocity;
    VolcanicFlowKind kind{VolcanicFlowKind::Lava};
    uint64_t source{};
    double coreTemperatureK{}, baseTemperatureK{};
};

struct VolcanicFlowUpdate {
    uint64_t revision{};
    double solvedSeconds{};
    std::vector<VolcanicFlowPatch> changedPatches;
    bool ready{};
};

struct VolcanicMobile {
    double volumeM3{}; // dense-rock equivalent; conserved when ash expands or settles
    double kelvin{};
    double headM{}; // kinetic head at the base of a density current
    double velocityX{}, velocityZ{};
    double silicaMassFraction{};
    double surfaceKelvin{}, baseKelvin{}, exposureSeconds{};
};

struct VolcanicFlowWeather {
    double airTemperatureK{288.0};
    double windMps{}, rainMps{};
    double timeSeconds{-1e30};
};

struct VolcanicFlowGround {
    double altitudeM{}, waterM{-1e5};
    double groundTemperatureK{288.0}, iceM{};
    material::Material substrate{material::Material::Soil};
};

struct VolcanicFlowRegion {
    geometry::TangentAnchor anchor;
    int32_t site{-1};
    uint64_t source{};
    bool silicic{};
    size_t depositIndex{};
    VolcanicFlowWeather weather;
    std::unordered_map<uint32_t, VolcanicFlowGround> ground;
    std::array<std::map<uint32_t, VolcanicMobile>, 2> mobile;
    // Solidified crust continues conducting heat into the substrate until the body cools.
    std::map<uint32_t, VolcanicMobile> cooling;
};

struct VolcanicDebitedAsh {
    uint64_t eventId{};
    double fromSeconds{};
    double toSeconds{};
    double massKg{};
    double scale{};
    double temperatureK{};
    double heatWatts{};
    double vapourKgS{};
};

struct VolcanicCoolingOutput {
    double lavaHeatLostJ{};
    double groundHeatJ{};
    double airHeatJ{};
    double waterHeatJ{};
    double steamMassKg{};
    double iceHeatJ{};
    double meltWaterM3{};

    VolcanicCoolingOutput& operator+=(const VolcanicCoolingOutput& rhs) noexcept {
        lavaHeatLostJ += rhs.lavaHeatLostJ;
        groundHeatJ += rhs.groundHeatJ;
        airHeatJ += rhs.airHeatJ;
        waterHeatJ += rhs.waterHeatJ;
        steamMassKg += rhs.steamMassKg;
        iceHeatJ += rhs.iceHeatJ;
        meltWaterM3 += rhs.meltWaterM3;
        return *this;
    }
};

struct VolcanicFlowState {
    double solvedSeconds{};
    bool initialized{};
    std::map<int32_t, VolcanicFlowRegion> regions;
    std::unordered_set<int32_t> overlappingSites;
    std::shared_ptr<VolcanicDepositSnapshot> deposits;
    std::array<double, 2> emittedM3{}, settledM3{}, boundaryM3{};
    double emittedAshM3{}, emittedAshKg{};
    double debitedEnthalpyJ{}, debitedWaterM3{}, debitedCarbonMol{};
    double lavaHeatLostJ{}, groundHeatJ{}, airHeatJ{}, waterHeatJ{}, steamMassKg{}, iceHeatJ{}, meltWaterM3{};
    uint64_t geologyRevision{};
    std::vector<VolcanicDebitedAsh> ashDebits;
    std::map<int32_t, std::vector<VolcanicFlowWeather>> weatherHistory;
};

} // namespace derivean::volcanism
