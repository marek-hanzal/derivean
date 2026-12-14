#pragma once
#include "gravity/schema/GravityField.hpp"
#include "gravity/schema/GravitySample.hpp"
#include <expected>
#include <string>

namespace derivean::render {
// Keep one point query for the numerical readout and every camera.
struct GravityProbe {
    const simulation::gravity::GravityView field;
    const world::Vector3Double positionMeters;
    const simulation::gravity::GravitySample sample;
    const double magnitudeMetersPerSecondSquared;

  private:
    // A caller cannot bind a previous reading to a new field or move just the arrow origin.
    friend std::expected<GravityProbe, std::string> readGravityProbe(const simulation::gravity::GravityView&,
                                                                     world::Vector3Double);

    GravityProbe(const simulation::gravity::GravityView& source, world::Vector3Double position,
                 simulation::gravity::GravitySample reading, double magnitude)
        : field(source), positionMeters(position), sample(reading), magnitudeMetersPerSecondSquared(magnitude) {
    }
};
} // namespace derivean::render
