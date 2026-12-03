#pragma once

#include "core/service/Workers.hpp"
#include "core/type/Vec.hpp"
#include "geometry/fn/TangentAnchor.hpp"
#include "sphere/type/SphereWorld.hpp"
#include "water/type/WaveState.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <cstdint>
#include <limits>
#include <optional>

namespace derivean::water {

// Raw terrain samples reused across tides/weather. Owners invalidate after in-place geometry edits.
struct WaterFlowTerrain {
    struct Column {
        double ground;
        double freshwaterLevel;
        double riverDischarge;
        bool oceanConnected;
        material::Material material{material::Material::Bedrock};
        bool marinePool{false};
        double riverLevel{ocean::DryWaterLevel};
        geometry::Vec3 riverVelocity{};
    };

    uint64_t planetSeed{};
    double planetTime{};
    bool hasPlanet{};
    geometry::TangentAnchor anchor;
    double originX{}, originZ{};
    std::vector<Column> centers;
    std::vector<std::optional<Column>> midpoints;
};

// Traces local wind fetch and basin exposure for the incoming swell boundary.
WaveForcing computeWaveForcing(
    const planet::Planet& planet,
    const geometry::TangentAnchor& anchor,
    double eyeX,
    double eyeZ,
    double windX,
    double windZ,
    double seaLevel,
    double tideHeight,
    double localCurrentX = 0.0,
    double localCurrentZ = 0.0,
    double localBedDepth = 40.0);

WaveForcing computeWaveForcing(
    const sim::SphereWorld& world,
    const geometry::TangentAnchor& anchor,
    double eyeX,
    double eyeZ,
    double windX,
    double windZ,
    double seaLevel,
    double tideHeight,
    double localCurrentX = 0.0,
    double localCurrentZ = 0.0,
    double localBedDepth = 40.0);

// Builds a local 64x64 bathymetry and connected current map at the world calendar time.
WaterFlowGrid buildWaterFlowGrid(
    const planet::Planet& planet,
    geometry::Vec3 moonDir,
    const geometry::TangentAnchor& anchor,
    double centerX,
    double centerZ,
    double seaLevel,
    double tideHeight,
    double springNeap,
    double windX,
    double windZ,
    double calendarSeconds,
    WaterFlowTerrain* terrain = nullptr,
    core::Workers* pool = nullptr,
    double refAirTempC = 15.0,
    double refElevM = 0.0);

WaterFlowGrid buildWaterFlowGrid(
    const sim::SphereWorld& world,
    const geometry::TangentAnchor& anchor,
    double centerX,
    double centerZ,
    double seaLevel,
    double tideHeight,
    double springNeap,
    double windX,
    double windZ,
    double calendarSeconds,
    WaterFlowTerrain* terrain = nullptr,
    core::Workers* pool = nullptr,
    double refAirTempC = 15.0,
    double refElevM = 0.0);

// Evaluates an analytic vortex field in unrestricted water. Use sampleWaterFlow for terrain-aware queries.
void evalVorticesAt(
    const std::vector<WaterVortex>& vortices,
    double x,
    double z,
    double& outFunnelDrop,
    double& outVx,
    double& outVz,
    double& outDownPull,
    core::Vec2* outSlope = nullptr,
    uint16_t expectedBody = std::numeric_limits<uint16_t>::max());

WaterVortexSample sampleWaterVortices(const WaterFlowGrid& grid, double x, double z,
                                     WaterMedium expected = WaterMedium::Any);

// Velocity, wet depth and funnel are restricted to the queried cell's water body and medium.
WaterFlowSample sampleWaterFlow(const WaterFlowGrid& grid, double x, double z,
                                WaterMedium expected = WaterMedium::Any);

} // namespace derivean::water
