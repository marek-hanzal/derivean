#include "ui/planet/fn/MotionReadings.hpp"
#include "ui/planet/fn/InspectionRows.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>

namespace derivean::application::ui {
namespace {
std::string coordinates(world::Vector3Double vector) {
    return std::format("X {:+.5g}   Y {:+.5g}   Z {:+.5g}", vector.coordinateX, vector.coordinateY, vector.coordinateZ);
}

std::string vectorRows(std::string_view name, world::Vector3Double vector, std::string_view unit) {
    const auto magnitude = std::hypot(vector.coordinateX, vector.coordinateY, vector.coordinateZ);
    return row(name, std::format("{:.8g} {}", magnitude, unit)) +
           std::format("<div class='note'>{}</div>", coordinates(vector));
}
} // namespace

std::string layerVector(engine::planetView::Layer layer, const engine::planetView::Reading& reading) {
    using engine::planetView::Layer;
    if (layer == Layer::speed && reading.material) {
        return coordinates(reading.material->velocityMetersPerSecond);
    }
    if (!reading.acceleration) {
        return {};
    }
    if (layer == Layer::pressureAcceleration) {
        return coordinates(reading.acceleration->pressureMetersPerSecondSquared);
    }
    if (layer == Layer::gravityAcceleration) {
        return coordinates(reading.acceleration->gravityMetersPerSecondSquared);
    }
    if (layer == Layer::resultantAcceleration && reading.resultantMetersPerSecondSquared) {
        return coordinates(*reading.resultantMetersPerSecondSquared);
    }
    return {};
}

std::string motionReport(const engine::planetView::Reading& reading) {
    if (!reading.material) {
        return {};
    }
    std::string values;
    if (reading.acceleration && reading.resultantMetersPerSecondSquared) {
        values += vectorRows("Pressure", reading.acceleration->pressureMetersPerSecondSquared, "m/s²");
        values += vectorRows("Gravity", reading.acceleration->gravityMetersPerSecondSquared, "m/s²");
        values += vectorRows("Net acceleration", *reading.resultantMetersPerSecondSquared, "m/s²");
    }
    values += vectorRows("Mean velocity", reading.material->velocityMetersPerSecond, "m/s");
    auto report = group(std::format("Volume {} · planet axes", reading.material->point), values);
    if (reading.velocityMetersPerSecond) {
        report += vectorRows("Velocity at site", *reading.velocityMetersPerSecond, "m/s");
    }
    return report;
}

std::string materialTravel(const engine::planetView::Selection& selection, const engine::planetView::Reading& reading) {
    const auto& origin = selection.materialOrigin;
    const auto& current = reading.trackedMaterial;
    if (!origin || origin->siteMeters != reading.positionMeters) {
        return {};
    }
    const auto heading = std::format("Following volume {} from revision {}", origin->point, origin->revision);
    if (!current) {
        return group(heading,
                     "<div class='note'>The original volume can no longer be identified. Select a new site.</div>");
    }
    std::string values;
    if (current->revision != origin->revision) {
        const auto displacement = world::subtractVectors(current->centroidMeters, origin->centroidMeters);
        values = vectorRows("Centroid displacement", displacement, "m");
        values +=
            row("Volume change", std::format("{:+.8g} m³", current->volumeCubicMeters - origin->volumeCubicMeters));
        values +=
            row("Temperature change", std::format("{:+.8g} K", current->temperatureKelvin - origin->temperatureKelvin));
    }
    values += "<div class='note'>Centroid in meters</div>";
    values += std::format("<div class='note'>{}</div>", coordinates(current->centroidMeters));
    values += row("Volume", std::format("{:.8g} m³", current->volumeCubicMeters));
    values += row("Temperature", std::format("{:.8g} K", current->temperatureKelvin));
    for (const auto& component : current->components) {
        values += row(componentName(component.component), std::format("{:.8g} kg", component.kilograms));
    }
    return group(heading, values);
}
} // namespace derivean::application::ui
