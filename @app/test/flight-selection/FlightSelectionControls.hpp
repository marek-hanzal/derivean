#pragma once
#include "planet/schema/LocalTerrainRayReading.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include <nlohmann/json.hpp>

namespace derivean::application::test {
enum class FlightMeasurements { withGravity, geometryOnly };
LocalTerrainControl::Snapshot snapshotFor(engine::test::terrainChecks::ControlPoints points, std::uint64_t revision,
                                          FlightMeasurements measurements = FlightMeasurements::withGravity);
LocalTerrainControl::Snapshot snapshotFor(const engine::voxelStream::Source& source, FlightMeasurements measurements);
LocalTerrainControl::Frame submit(LocalTerrainControl& terrain, const LocalTerrainControl::Snapshot& snapshot,
                                  SDL_Rect viewport, double eyeY, double sign = 1);
LocalTerrainControl::Frame submit(LocalTerrainControl& terrain, const LocalTerrainControl::Snapshot& snapshot,
                                  SDL_Rect viewport, const engine::camera::FlightState& pose, bool expectNative = true);
nlohmann::json readScreen(const LocalTerrainFrame& frame, double horizontal, double vertical);
LocalTerrainRayReading checkPixel(LocalTerrainControl& terrain, const LocalTerrainControl::Frame& frame, bool visible,
                                  unsigned column = 544, unsigned row = 362);
void checkFlightAim();
void checkFlightRevision();
void checkFlightMapReturn();
void checkFlightMapArrival();
void checkFlightDrawable();
void checkFlightPages();
void checkFlightSource();
void checkFlightCrossing();
void checkFlightGrazing();
} // namespace derivean::application::test
