#include "ui/NeighborhoodDesktopTests.hpp"
#include "ui/Player.hpp"

namespace derivean::application::test {
void verifyDesktopNeighborhoods(const Player& player, const PlanetFrame& frame) {
    require(frame.inspectorVisible && frame.selection && frame.selection->neighborhoods.size() == 2,
            "visible inspector is missing its two neighborhoods");
    const auto& smaller = frame.selection->neighborhoods[0];
    const auto& larger = frame.selection->neighborhoods[1];
    require(smaller.halfWidthMeters == 100'000 && larger.halfWidthMeters == 500'000 &&
                smaller.volume.occupiedCubicMeters > 0 &&
                larger.volume.occupiedCubicMeters > smaller.volume.occupiedCubicMeters,
            "inspector neighborhoods have incorrect support");
    const auto& fields = frame.status.snapshot->sample->matter->fields;
    require(frame.selection->reference.fields == fields && smaller.volume.fields == fields &&
                larger.volume.fields == fields,
            "point and neighborhood readings use different revisions");
    const auto report = ui::element(player.document, "readings").GetInnerRML();
    require(report.contains("Gravity at point") && report.contains("200 km cube around point") &&
                report.contains("1000 km cube around point") && report.contains("Temperature · by mass") &&
                report.contains("Pressure · by occupied volume") && report.contains("Liquid · by mass"),
            "inspector omitted readings or their physical weights");
    const auto planet = ui::element(player.document, "runDetails").GetInnerRML();
    require(planet.contains("Initial volumes") && planet.contains("Active volumes") &&
                planet.contains(std::to_string(fields->extents.size())),
            "inspector omitted initial or active resolution");
}
} // namespace derivean::application::test
