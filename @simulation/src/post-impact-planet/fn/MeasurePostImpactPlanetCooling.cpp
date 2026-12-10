#include "post-impact-planet/fn/MeasurePostImpactPlanetCooling.hpp"

#include "post-impact-cooling/fn/MeasurePostImpactSolidDepth.hpp"
#include "post-impact-covered-melt/fn/CapturePostImpactCoveredMeltLayer.hpp"
#include "post-impact-lid-load/fn/MeasurePostImpactLidBoundaryLoad.hpp"
#include "post-impact-lid-strain/fn/BuildPostImpactLidStrainProfile.hpp"
#include "post-impact-lid-transport/fn/ReadPostImpactLidTransport.hpp"
#include "post-impact-melt-connection/fn/MeasurePostImpactMeltConnection.hpp"
#include "post-impact-melt-connection/fn/PostImpactMeltEdgeIndex.hpp"
#include "post-impact-melt-cooling/fn/CouplePostImpactMeltCooling.hpp"
#include "post-impact-melt-pressure/fn/MeasurePostImpactMeltPressure.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-relief/fn/MeasurePostImpactLidVolumeChange.hpp"

#include <array>
#include <vector>

namespace derivean::simulation::postImpact {

PostImpactSurfaceContraction measurePostImpactRegionalContraction(PostImpactPlanetSession& session,
                                                                  const RegionalCoolingFrame& frame,
                                                                  std::size_t region) {
    auto& shells = session.readingShells;
    const auto& column = frame.columns[region];
    for (std::size_t depth = 0; depth < shells.size(); ++depth) {
        shells[depth].equilibrium = column.shells[depth].equilibrium;
    }
    const double solidDepth = measurePostImpactSolidDepthMeters(shells, column.surfaceTemperatureKelvin);
    const auto volumeChange = measurePostImpactLidVolumeChange(shells, column.surfaceTemperatureKelvin, solidDepth);
    return {solidDepth, volumeChange.totalCubicMetersPerSquareMeter -
                            session.initialLidVolumeChangeCubicMetersPerSquareMeter[region]};
}

PostImpactPlanetCooling measurePostImpactPlanetCooling(PostImpactPlanetSession& session,
                                                       const RegionalCoolingFrame& frame, double ageSeconds) {
    const auto& grid = postImpactPlanetGrid();
    auto& shells = session.readingShells;
    PostImpactPlanetCooling result{};
    std::array<std::vector<thermoelasticStrip::ThermalStrainSample>, postImpactPlanetRegionCount> lidStrainProfiles;
    result.origin = session.origin;
    result.lidDeformation = frame.lidDeformation;
    if (frame.lidDeformation) {
        result.lidTransport = readPostImpactLidTransport(*frame.lidDeformation);
    }
    result.radiatedEnergyJoules = frame.radiatedEnergyJoules;
    result.transferredHeatFromWarmRegionsJoules = frame.transferredHeatFromWarmRegionsJoules;
    for (std::size_t region = 0; region < frame.columns.size(); ++region) {
        const double area = grid.cellAreasSquareMeters[region];
        const auto& column = frame.columns[region];
        result.surfaceTemperaturesKelvin[region] = column.surfaceTemperatureKelvin;
        result.absorbedEnergyJoules += session.insolation[region] * area * ageSeconds;
        const auto contraction = measurePostImpactRegionalContraction(session, frame, region);
        result.surfaceContraction[region] = contraction;
        result.solidLidVolumeChangeCubicMeters += contraction.volumeChangeCubicMetersPerSquareMeter * area;
        lidStrainProfiles[region] =
            buildPostImpactLidStrainProfile(shells, column.surfaceTemperatureKelvin, contraction.solidDepthMeters);
        for (const auto& shell : column.shells) {
            result.storedEnergyLossJoules -= shell.enthalpyChangeJoulesPerSquareMeter * area;
        }
    }
    for (std::size_t edgeIndex = 0; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        result.lidBoundaryLoads[edgeIndex] = measurePostImpactLidBoundaryLoad(lidStrainProfiles[edge.firstCellIndex],
                                                                              lidStrainProfiles[edge.secondCellIndex]);
    }
    const auto meltEdgeIndex = postImpactMeltEdgeIndex(grid);
    const auto& meltEdge = grid.edges[meltEdgeIndex];
    const auto firstRegion = meltEdge.firstCellIndex;
    const auto secondRegion = meltEdge.secondCellIndex;
    const std::array regionalGeometry{readRegionalCoolingShells(session, firstRegion),
                                      readRegionalCoolingShells(session, secondRegion)};
    result.meltConnection = measurePostImpactMeltConnection(
        session.setup.shells, {frame.columns[firstRegion].shells, frame.columns[secondRegion].shells},
        {session.initialEnthalpy[firstRegion], session.initialEnthalpy[secondRegion]},
        {result.surfaceContraction[firstRegion].solidDepthMeters,
         result.surfaceContraction[secondRegion].solidDepthMeters},
        meltEdgeIndex, meltEdge, grid.planetRadiusMeters, regionalGeometry);
    if (auto& connection = *result.meltConnection; connection.passage) {
        connection.pressure =
            measurePostImpactMeltPressure(regionalGeometry, *connection.passage, meltEdge.edgeLengthMeters);
        if (!session.meltCoolingEvent) {
            result.coveredMeltLayer = capturePostImpactCoveredMeltLayer(session, frame, connection, grid);
        }
    }
    if (session.meltCoolingEvent) {
        result.meltCooling = readPostImpactMeltCooling(session, frame);
    }
    return result;
}

} // namespace derivean::simulation::postImpact
