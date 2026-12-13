#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "plate-contact/fn/PlateContact.hpp"
#include "plate-regions/fn/PlateRegions.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using planet::identifyPlateRegions;
using planet::PlateSurvey;
using world::scaleVector;
using world::Vector3Double;

std::span<planet::PlateLayerMotion> surface(PlateSurvey& survey) {
    return std::span(survey.layers).last(survey.columns.size());
}

PlateSurvey blankSurvey(const std::shared_ptr<const world::WorldGrid>& grid) {
    const auto inventory = planet::makeInitialInventory(grid, std::nullopt).value();
    const auto profile = planet::deriveHydrostaticProfile(inventory).value();
    const auto network = planet::buildMantleNetwork(*grid, profile);
    if (!network) {
        throw std::runtime_error("Missing surface neighbors");
    }
    PlateSurvey survey;
    for (const auto& sides : network->edgeBySide) {
        survey.columns.push_back({.connectedFraction = 1., .interfaces = sides});
    }
    for (const auto& edge : network->edges) {
        survey.interfaces.push_back({edge, planet::plateContactGeometry(*grid, edge).value(), {}});
    }
    survey.layers.resize(planet::mantleLayers * survey.columns.size());
    return survey;
}

void measure(PlateSurvey& survey, const world::WorldGrid& grid, const auto& rotation) {
    auto layers = surface(survey);
    for (unsigned cell = 0; cell < layers.size(); ++cell) {
        const auto angular = rotation(cell);
        layers[cell].radiusMeters = grid.planetRadiusMeters;
        layers[cell].angularVelocityRadiansPerSecond = angular;
        layers[cell].tangentVelocityMetersPerSecond =
            world::computeCrossProduct(angular, scaleVector(grid.cellDirections[cell], grid.planetRadiusMeters));
    }
    for (auto& contact : survey.interfaces) {
        contact.motion = planet::plateContactMotion(
            contact.geometry, layers[contact.edge.first].angularVelocityRadiansPerSecond,
            layers[contact.edge.second].angularVelocityRadiansPerSecond, grid.planetRadiusMeters);
    }
}

bool allLabels(const PlateSurvey& survey, std::optional<std::uint32_t> label) {
    return std::ranges::all_of(survey.columns, [&](const auto& column) {
        return column.region == label;
    });
}

void checkFields(int& failures, const world::WorldGrid& grid, PlateSurvey survey) {
    survey.layers.front().angularVelocityRadiansPerSecond = {0., 0., 1.};
    for (auto& motion : surface(survey)) {
        motion.outwardVelocityMetersPerSecond = 1.;
    }
    for (double rate : {1.e-16, -1.e-240, 0.}) {
        measure(survey, grid, [&](unsigned) {
            return Vector3Double{0., 0., rate};
        });
        requireSimulationCondition(
            failures, identifyPlateRegions(survey) && allLabels(survey, rate == 0. ? std::nullopt : std::optional{0u}),
            "Rigid motion across all seams and both stationary poles, then erase labels at rest");
    }

    std::ranges::reverse(survey.interfaces);
    for (std::uint32_t index = 0; index < survey.interfaces.size(); ++index) {
        const auto& edge = survey.interfaces[index].edge;
        survey.columns[edge.first].interfaces[edge.firstSide] = index;
        survey.columns[edge.second].interfaces[edge.secondSide] = index;
    }

    // Smooth variation in angular speed and mild strain on both sides. Reverse the
    // motion of one panel to create a closed active boundary on the same topology.
    const auto panelSize = grid.panelWidth * grid.panelWidth;
    for (auto& layer : surface(survey)) {
        layer.strainRatePerSecond = 1.e-17;
    }
    for (bool reverse : {false, true, false}) {
        measure(survey, grid, [&](unsigned cell) {
            const double rate = 1.e-16 + 1.e-17 * grid.cellDirections[cell].coordinateZ;
            return Vector3Double{0., 0., reverse && cell < panelSize ? -rate : rate};
        });
        bool matches = identifyPlateRegions(survey);
        for (unsigned cell = 0; cell < survey.columns.size(); ++cell) {
            matches &= survey.columns[cell].region == (reverse && cell >= panelSize ? panelSize : 0u);
        }
        requireSimulationCondition(
            failures, matches,
            "Gradual deformation stays connected, opposing motion splits the panel, resumption reunites it");
    }
    for (auto& layer : surface(survey)) {
        layer.strainRatePerSecond = 2.e-16;
    }
    requireSimulationCondition(failures, identifyPlateRegions(survey) && allLabels(survey, std::nullopt),
                               "Distributed strain faster than common rotation leaves no coherent interior");
}

void checkSeam(int& failures, const world::WorldGrid& grid, PlateSurvey survey) {
    for (auto& column : survey.columns) {
        column.connectedFraction = 0.;
    }
    const auto& seam = survey.interfaces[survey.columns.front().interfaces[0]];
    const auto first = seam.edge.first;
    const auto second = seam.edge.second;
    survey.columns[first].connectedFraction = survey.columns[second].connectedFraction = 1.;
    const auto& geometry = seam.geometry;
    const auto pairOnly = [&] {
        return survey.columns[first].region == std::min(first, second) &&
               survey.columns[second].region == std::min(first, second) &&
               std::ranges::count_if(survey.columns, [](const auto& column) {
                   return column.region.has_value();
               }) == 2;
    };

    measure(survey, grid, [&](unsigned) {
        return geometry.up;
    });
    requireSimulationCondition(failures, identifyPlateRegions(survey) && pairOnly(),
                               "Two solid neighbors join at a rotation pole on the seam despite surrounding melt");
    measure(survey, grid, [&](unsigned cell) {
        return scaleVector(geometry.up, cell == first ? 2. : 0.25);
    });
    requireSimulationCondition(failures, identifyPlateRegions(survey) && allLabels(survey, std::nullopt),
                               "Different spin separates cells even when both rotate about the contact midpoint");

    // With mean rotation 1 rad/s, impose a jump of 1/2 or 3/2 spacings per second.
    // The angular difference alone is below 1 rad/s on this grid.
    for (double rate : {0.5, -1.5, 1.5}) {
        for (auto axis : {geometry.normal, geometry.strike}) {
            measure(survey, grid, [&](unsigned cell) {
                const double change = rate * geometry.separationMeters / grid.planetRadiusMeters;
                return scaleVector(axis, 1. + (cell == first ? -0.5 : 0.5) * change);
            });
            requireSimulationCondition(
                failures, identifyPlateRegions(survey) && (rate == 0.5 ? pairOnly() : allLabels(survey, std::nullopt)),
                "Slow relative motion joins, rapid slip, convergence and opening each cut the seam");
        }
    }

    measure(survey, grid, [&](unsigned cell) {
        const double change = 0.75 * geometry.separationMeters / grid.planetRadiusMeters;
        return world::addVectors(geometry.up, scaleVector(world::addVectors(geometry.strike, geometry.normal),
                                                          (cell == first ? -0.5 : 0.5) * change));
    });
    requireSimulationCondition(failures, identifyPlateRegions(survey) && allLabels(survey, std::nullopt),
                               "Combined slip and opening exceed one spacing though neither component does alone");

    measure(survey, grid, [](unsigned) {
        return Vector3Double{0., 0., 1.};
    });
    auto& column = survey.columns[first];
    auto& motion = surface(survey)[second];
    motion.strainRatePerSecond = 0.5;
    column.fracturedThicknessFraction = 0.00025;
    requireSimulationCondition(failures, identifyPlateRegions(survey) && pairOnly(),
                               "A shallow fault leaves nearly the full section");
    column.fracturedThicknessFraction = 0.5;
    requireSimulationCondition(failures, identifyPlateRegions(survey) && allLabels(survey, std::nullopt),
                               "At equal rates the weaker intact section no longer dominates");
    motion.strainRatePerSecond = std::nextafter(0.5, 0.);
    requireSimulationCondition(failures, identifyPlateRegions(survey) && pairOnly(),
                               "One representable strain increment below equality restores the pair");
    column.connectedFraction = 0.75;
    requireSimulationCondition(failures, identifyPlateRegions(survey) && allLabels(survey, std::nullopt),
                               "Partial melt and fractured depth jointly reduce coherence");
    motion.strainRatePerSecond = 0.;
    column.fracturedThicknessFraction = 1.;
    requireSimulationCondition(failures, identifyPlateRegions(survey) && allLabels(survey, std::nullopt),
                               "No intact section, no pair, no singleton labels");
}

void checkRejections(int& failures, const world::WorldGrid& grid, PlateSurvey survey) {
    measure(survey, grid, [](unsigned) {
        return Vector3Double{1., 1., 0.};
    });
    for (auto& column : survey.columns) {
        column.region = 3;
    }
    auto invalid = survey;
    const auto expectRejection = [&](const char* description) {
        requireSimulationCondition(failures, !identifyPlateRegions(invalid) && allLabels(invalid, 3), description);
        invalid = survey;
    };
    invalid.layers.pop_back();
    expectRejection("Reject incomplete surface motion");
    invalid.interfaces.pop_back();
    expectRejection("Reject a missing wall");
    invalid.interfaces.back().edge.second = grid.totalCellCount;
    expectRejection("Reject an unknown column");
    invalid.interfaces.back().edge.firstSide = 4;
    expectRejection("Reject a radial side");
    invalid.columns.front().interfaces.fill(0);
    expectRejection("Reject a nonreciprocal wall index");
    invalid.columns.front().connectedFraction = NAN;
    expectRejection("Reject a nonfinite connected fraction");
    invalid.columns.back().fracturedThicknessFraction = 1.5;
    expectRejection("Reject a fracture deeper than the available layer");
    invalid.layers.back().strainRatePerSecond = -1.;
    expectRejection("Reject a negative strain invariant");
    invalid.layers.back().angularVelocityRadiansPerSecond.coordinateZ = INFINITY;
    expectRejection("Reject a nonfinite angular velocity");
    invalid.interfaces.back().geometry.separationMeters = 0.;
    expectRejection("Reject zero spacing");
    invalid.interfaces.back().motion.slidingMetersPerSecond = NAN;
    expectRejection("A nonfinite slip on the last edge must not publish partial regions");
}

} // namespace

int runPlateRegionsTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(7, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    const auto survey = blankSurvey(grid);
    checkFields(failures, *grid, survey);
    checkSeam(failures, *grid, survey);
    checkRejections(failures, *grid, survey);
    return failures;
}

} // namespace derivean::simulation::test
