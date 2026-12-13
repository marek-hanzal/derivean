#include "plate-survey/fn/SurveyPlates.hpp"

#include "fault-history/schema/FaultState.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "plate-contact/fn/PlateContact.hpp"
#include "plate-regions/fn/PlateRegions.hpp"
#include "plate-rheology/fn/PlateRheology.hpp"
#include "plate-survey/schema/PlateSurvey.hpp"
#include "relief-profile/fn/ReliefTransfers.hpp"
#include "surface-strain/fn/SurfaceStrain.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-volume/fn/SectorVolume.hpp"

#include <numeric>
#include <stdexcept>

namespace derivean::simulation::planet {
namespace {

bool indexMarkers(const world::WorldGrid& grid, const FaultState& faults, PlateWorkspace& workspace,
                  PlateSurvey& survey) {
    const auto width = grid.totalCellCount;
    const auto& markers = faults.markers;
    if (markers.size() != width) {
        return false;
    }
    auto& offsets = survey.markerOffsets;
    offsets.resize(width + 1);
    auto& cells = workspace.markerCells;
    cells.resize(width);
    for (std::size_t index = 0; index < width; ++index) {
        if (markers[index].lengthMeters > 0.) {
            const auto cell = world::locateSurfaceCell(grid, markers[index].direction);
            if (cell >= width) {
                return false;
            }
            cells[index] = cell;
            ++offsets[cell];
        }
    }
    // Inclusive ends become exclusive starts during reverse insertion.
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    survey.markerIndices.resize(offsets.back());
    for (auto index = width; index > 0; --index) {
        if (markers[index - 1].lengthMeters > 0.) {
            survey.markerIndices[--offsets[cells[index - 1]]] = index - 1;
        }
    }
    return true;
}

bool surveyLayers(const world::WorldGrid& grid, const MantleNetwork& network, std::span<const double> heights,
                  PlateWorkspace& workspace, const MantleFlow& flow, PlateSurvey& survey, bool reuseSurfaceMotion) {
    const auto width = grid.totalCellCount;
    const auto edges = network.edges.size();
    constexpr auto top = mantleLayers - 1;
    const auto& radii = grid.sphericalRadiiMeters;
    const double referenceVolume = world::sectorVolumeCubicMeters(1., radii[top], radii[top + 1]);
    const double seconds = flow.durationSeconds;
    auto& kilogramsPerSecond = workspace.requestedKilogramsPerSecond;
    kilogramsPerSecond.resize(edges);
    if (reuseSurfaceMotion && (workspace.motion.size() != width || radii[top + 1] != grid.planetRadiusMeters ||
                               !(referenceVolume > 0.) || !std::isfinite(referenceVolume))) {
        return false;
    }
    workspace.motion.resize(width);
    survey.layers.resize(mantleLayers * width);
    survey.columns.resize(width);
    const auto radialMassCounts = [&](std::size_t face, std::size_t cell) {
        return face == 0 ? world::QuantityCount{}
                         : flow.transfers[mantleLayers * edges + (face - 1) * width + cell].mass;
    };
    // Consume the settled upper motion before reusing its storage for deeper layers.
    for (std::size_t layer = mantleLayers; layer-- > 0;) {
        const double density =
            layer == top ? network.densityKilogramsPerCubicMeter : network.basalDensityKilogramsPerCubicMeter;
        const double lower = radii[layer];
        const double upper = radii[layer + 1];
        const double radius = layer == top ? upper : std::midpoint(lower, upper);
        const double volume = world::sectorVolumeCubicMeters(1., lower, upper);
        const double fraction = world::sectorVolumeCubicMeters(1., lower, radius) / volume;
        if (layer != top || !reuseSurfaceMotion) {
            // The wall weights include the top density. Express the same volume rate
            // as a mass rate at that density before rescaling the reference geometry.
            const double densityRatio = network.densityKilogramsPerCubicMeter / density;
            for (std::size_t edge = 0; edge < edges; ++edge) {
                kilogramsPerSecond[edge] =
                    world::massKilograms(flow.transfers[layer * edges + edge]) / seconds * densityRatio;
            }
            if (!reconstructLayerMotion(*network.strain, kilogramsPerSecond, volume / referenceVolume, radius,
                                        workspace.motion)) {
                return false;
            }
        }
        const double ratio = radius / grid.planetRadiusMeters;
        for (std::uint32_t cell = 0; cell < width; ++cell) {
            const auto& motion = workspace.motion[cell];
            auto& sample = survey.layers[layer * width + cell];
            sample.radiusMeters = radius;
            sample.tangentVelocityMetersPerSecond = motion.tangentDisplacementMeters;
            sample.angularVelocityRadiansPerSecond = motion.rotationRadians;
            sample.strainRatePerSecond = plateStrainRate(motion);
            if (layer == top) {
                sample.outwardVelocityMetersPerSecond = (heights[cell] - flow.openingHeightsMeters[cell]) / seconds;
                const auto& section = workspace.sections[cell];
                auto& column = survey.columns[cell];
                column.interfaces = network.edgeBySide[cell];
                column.connectedFraction = section.strength.shearModulusPascals / intactShearModulusPascals;
                column.fracturedThicknessFraction = section.fracturedThicknessFraction;
                column.stressPascals =
                    plateStressPascals(workspace.resistance[cell], motion, section.volumeCubicMeters);
                if (!std::isfinite(column.stressPascals)) {
                    return false;
                }
            } else {
                auto upperMassCounts = radialMassCounts(layer + 1, cell);
                if (layer + 1 == top) {
                    // Springel (2010), equations 9–12. Exchange is relative to the moving face.
                    // With a fixed base and constant density the stock gain is the swept mass.
                    // Add it before rounding to recover the outward flow in the planet frame.
                    const auto relief = reliefTransfers(network, flow, width, cell);
                    if (!relief ||
                        __builtin_add_overflow(upperMassCounts, relief->basalMassGainCounts, &upperMassCounts)) {
                        return false;
                    }
                }
                // A constant angular field through a layer has lateral
                // divergence proportional to sector volume. Integrate
                // continuity from the lower face to the radial midpoint.
                const double outward = std::lerp(world::massKilograms({.mass = radialMassCounts(layer, cell)}),
                                                 world::massKilograms({.mass = upperMassCounts}), fraction);
                const double area = grid.cellAreasSquareMeters[cell] * ratio * ratio;
                sample.outwardVelocityMetersPerSecond = outward / (density * area * seconds);
            }
            if (!std::isfinite(sample.outwardVelocityMetersPerSecond) || !std::isfinite(sample.strainRatePerSecond)) {
                return false;
            }
        }
    }
    return true;
}

bool surveyInterfaces(const world::WorldGrid& grid, const MantleNetwork& network, PlateSurvey& survey) {
    const auto surface = std::span{survey.layers}.last(grid.totalCellCount);
    survey.interfaces.reserve(network.edges.size());
    if (network.plateContactGeometry.size() != network.edges.size()) {
        return false;
    }
    for (std::size_t index = 0; index < network.edges.size(); ++index) {
        const auto& edge = network.edges[index];
        const auto& geometry = network.plateContactGeometry[index];
        if (edge.first >= surface.size() || edge.second >= surface.size() || edge.first == edge.second ||
            edge.firstSide >= 4 || edge.secondSide >= 4 || network.edgeBySide[edge.first][edge.firstSide] != index ||
            network.edgeBySide[edge.second][edge.secondSide] != index) {
            return false;
        }
        try {
            const auto motion =
                plateContactMotion(geometry, surface[edge.first].angularVelocityRadiansPerSecond,
                                   surface[edge.second].angularVelocityRadiansPerSecond, grid.planetRadiusMeters);
            survey.interfaces.push_back({edge, geometry, motion});
        } catch (const std::invalid_argument&) {
            return false;
        } catch (const std::overflow_error&) {
            return false;
        }
    }
    return true;
}

} // namespace

bool surveyPlates(const world::WorldGrid& grid, const MantleNetwork& network,
                  std::span<const double> closingHeightsMeters, PlateWorkspace& workspace, MantleFlow& flow,
                  bool reuseSurfaceMotion) {
    const auto width = grid.totalCellCount;
    if (!network.strain || !flow.faults || !(flow.durationSeconds > 0.) || !std::isfinite(flow.durationSeconds) ||
        !(network.densityKilogramsPerCubicMeter > 0.) || !std::isfinite(network.densityKilogramsPerCubicMeter) ||
        !(network.basalDensityKilogramsPerCubicMeter > 0.) ||
        !std::isfinite(network.basalDensityKilogramsPerCubicMeter) || network.edges.size() != 2 * width ||
        network.edgeBySide.size() != width || grid.sphericalRadiiMeters.size() != mantleLayers + 2 ||
        grid.cellAreasSquareMeters.size() != width ||
        flow.transfers.size() != mantleLayers * network.edges.size() + (mantleLayers - 1) * width ||
        closingHeightsMeters.size() != width || flow.openingHeightsMeters.size() != width ||
        workspace.sections.size() != width || workspace.resistance.size() != width) {
        return false;
    }
    auto survey = std::make_shared<PlateSurvey>();
    if (!indexMarkers(grid, *flow.faults, workspace, *survey) ||
        !surveyLayers(grid, network, closingHeightsMeters, workspace, flow, *survey, reuseSurfaceMotion) ||
        !surveyInterfaces(grid, network, *survey) || !identifyPlateRegions(*survey)) {
        return false;
    }
    flow.plateSurvey = std::move(survey);
    return true;
}

} // namespace derivean::simulation::planet
