#include "planet-run/fn/CompositionRefinement.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "refinement-request/fn/RefinementRegion.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <utility>

namespace derivean::engine::planetRun {
namespace {
namespace refinement = simulation::refinement;
using Corner = std::array<double, 3>;
using Face = std::array<Corner, 3>;

// Sorting the actual corner coordinates identifies conforming contacts in the initial S08 partition.
Face faceKey(const world::MaterialVolume& extent, std::size_t opposite) {
    Face face;
    for (std::size_t index = 0; index < face.size(); ++index) {
        const auto corner = extent.cornersMeters[(opposite + index + 1) % extent.cornersMeters.size()];
        face[index] = {corner.coordinateX, corner.coordinateY, corner.coordinateZ};
    }
    std::ranges::sort(face);
    return face;
}

double ironMassFraction(const world::MaterialFields& fields, std::uint32_t point) {
    const auto components = world::pointComponents(fields, point);
    const auto iron =
        std::ranges::find(components, simulation::thermodynamics::ironComponent, &world::ComponentMass::component);
    return iron == components.end() ? 0 : iron->kilograms / world::pointProperties(fields, point).massKilograms;
}

// A box strictly inside the selected tetrahedron addresses only that owner through S09e.
std::expected<world::SpaceBox, std::string> interiorSupport(const world::MaterialVolume& extent) {
    const auto center = world::volumeCentroid(extent);
    double reachMeters = std::numeric_limits<double>::infinity();
    for (const auto& plane : world::volumePlanes(extent)) {
        const auto normal = plane.inward;
        const double normalOneNorm =
            std::abs(normal.coordinateX) + std::abs(normal.coordinateY) + std::abs(normal.coordinateZ);
        const double faceReachMeters = world::planeEvaluation(plane, center) / normalOneNorm;
        reachMeters = std::min(reachMeters, faceReachMeters);
    }
    const auto region = refinement::makeRefinementRegion(center, reachMeters * 0.5, reachMeters * 0.5);
    if (!region || !world::validBox(region->accuracy)) {
        return std::unexpected("No interior request support for the selected S08 composition interface");
    }
    return region->accuracy;
}

std::expected<std::vector<refinement::RefinementCandidate>, std::string> requests(
    const world::MatterView& matter, std::span<const std::size_t> layerByPoint,
    const simulation::graph::CalculationContext& context) {
    const auto& fields = *matter->fields;
    if (layerByPoint.size() != fields.extents.size()) {
        return std::unexpected("S08 layer mapping does not match the refinement source");
    }
    std::vector<double> fractions;
    fractions.reserve(fields.extents.size());
    std::map<Face, std::uint32_t> faceOwners;
    std::array<std::uint32_t, compositionInterfaceOwners> owners{};
    // Allow rounded initialization products, normalized mass fractions and their subtraction.
    constexpr double roundoffAllowance = 64 * std::numeric_limits<double>::epsilon();
    double strongestJump = roundoffAllowance;
    for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
        fractions.push_back(ironMassFraction(fields, point));
        const auto& extent = fields.extents[point];
        for (std::size_t opposite = 0; opposite < extent.cornersMeters.size(); ++opposite) {
            const auto [match, inserted] = faceOwners.try_emplace(faceKey(extent, opposite), point);
            if (inserted) {
                continue;
            }
            const auto neighbor = match->second;
            if (layerByPoint[point] == layerByPoint[neighbor]) {
                const double jump = std::abs(fractions[point] - fractions[neighbor]);
                // Equal jumps keep the first face in the committed owner and corner order.
                if (jump > strongestJump) {
                    strongestJump = jump;
                    owners = {neighbor, point};
                }
            }
        }
    }
    if (strongestJump == roundoffAllowance) {
        return {};
    }

    std::vector<refinement::RefinementCandidate> result;
    result.reserve(owners.size());
    for (const auto point : owners) {
        const auto support = interiorSupport(fields.extents[point]);
        if (!support) {
            return std::unexpected(support.error());
        }
        // The global search read every committed owner. The accuracy box selects one incident support.
        result.push_back({{"initial composition interface",
                           context.area,
                           context.interval,
                           {*support, matter->layout.coverage},
                           {"owner volume fraction", "1", "one composition interface", 0, maximumChildVolumeFraction},
                           {refinement::ActivitySource::materialRange, 1, true,
                            "largest represented same-layer iron mass fraction jump"},
                           {refinement::RefinementAxis::space, std::nullopt},
                           true},
                          {1, 0},
                          {}});
    }
    return result;
}
} // namespace

simulation::refinement::RefinementRequestLaw compositionRefinement(const world::MatterView& source,
                                                                   std::span<const std::size_t> layerByPoint,
                                                                   std::size_t pointLimit) {
    return compositionRefinement(
        source, std::make_shared<const std::vector<std::size_t>>(layerByPoint.begin(), layerByPoint.end()), pointLimit);
}

simulation::refinement::RefinementRequestLaw compositionRefinement(
    const world::MatterView& source, std::shared_ptr<const std::vector<std::size_t>> layerByPoint,
    std::size_t pointLimit) {
    return [source, layerByPoint = std::move(layerByPoint),
            pointLimit](const world::MatterView& matter, const simulation::graph::CalculationContext& context)
               -> std::expected<std::vector<refinement::RefinementCandidate>, std::string> {
        if (!source || !source->fields || !matter || !matter->fields) {
            return std::unexpected("Composition refinement requires source and candidate matter views with fields");
        }
        // S09e retries on a new view. The source layer order applies only to the view that supplied it.
        if (matter != source) {
            return {};
        }
        // Reserve both sides atomically, including a four-way subdivision on each side.
        const auto availablePoints = pointLimit - std::min(pointLimit, matter->fields->extents.size());
        if (availablePoints < maximumAddedCompositionPoints) {
            return {};
        }
        if (!layerByPoint) {
            return std::unexpected("S08 layer mapping does not match the refinement source");
        }
        return requests(matter, *layerByPoint, context);
    };
}
} // namespace derivean::engine::planetRun
