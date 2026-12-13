#include "fault-map/fn/PackFaultMap.hpp"

#include "fault-map/fn/FaultAppearance.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <limits>

namespace derivean::render::world {
namespace {

glm::vec3 components(::derivean::world::Vector3Double value) {
    return {value.coordinateX, value.coordinateY, value.coordinateZ};
}

} // namespace

std::vector<glm::vec4> packFaultMap(const PlanetSurfaceMap& map) {
    if (!hasFaultSurvey(map)) {
        return {};
    }
    const auto& survey = *map.faultSurvey;
    // One contiguous range per column. A shared trace is packed identically on
    // both sides of a seam. Numeric float offsets must remain exact on the GPU.
    constexpr std::size_t maximumRecords = 1U << static_cast<unsigned>(std::numeric_limits<float>::digits);
    constexpr std::size_t recordsPerTrace = 3;
    auto size = survey.tracesByCell.size();
    if (size > maximumRecords) {
        return {};
    }
    for (const auto& indices : survey.tracesByCell) {
        if (indices.size() > (maximumRecords - size) / recordsPerTrace) {
            return {};
        }
        size += recordsPerTrace * indices.size();
    }
    const double scale = faultScaleMeters(survey);
    std::vector<glm::vec4> records;
    records.reserve(size);
    records.resize(survey.tracesByCell.size());
    for (std::size_t cell = 0; cell < survey.tracesByCell.size(); ++cell) {
        const auto& indices = survey.tracesByCell[cell];
        // Keep displacement in the fourth component for intersectGlobeColumns.
        records[cell] = glm::vec4(records.size(), indices.size(), 0.f, map.surfaceHeight.values[cell]);
        for (const auto index : indices) {
            if (index >= survey.traces.size()) {
                return {};
            }
            const auto& trace = survey.traces[index];
            const auto radius = computeVectorLength(trace.frame.originMeters);
            if (!(radius > 0.) || !std::isfinite(radius) || !(trace.lengthMeters > 0.) ||
                !std::isfinite(trace.lengthMeters)) {
                return {};
            }
            // In the radial frame the endpoint rays have along/up = ±length/(2 radius).
            const double halfSlope = 0.5 * trace.lengthMeters / radius;
            const double extent = std::max(trace.accumulatedSlipMeters, trace.openingMeters);
            const double weight = scale > 0. ? extent / scale : 0.;
            records.emplace_back(components(trace.frame.axes[0]), static_cast<float>(halfSlope));
            records.emplace_back(components(trace.frame.axes[1]), static_cast<float>(0.8 + weight));
            records.emplace_back(faultColor(trace), 1.f);
        }
    }
    return records;
}

} // namespace derivean::render::world
