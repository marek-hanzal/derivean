#include "ViewChecks.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/ControlVolumes.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <numbers>

namespace derivean::engine::test::planetChecks {
namespace {
void checkDepthAnchor(const planetView::Source& source) {
    using namespace planetView;
    const View tilted{.latitudeRadians = std::numbers::pi / 2 - 0.25};
    const auto anchor = checked(pick(source, tilted, 1, 0.53, 0.44));
    const auto original = checked(inspect(source, anchor));
    const auto interior = checked(atDepth(source, anchor, 0.125));
    const auto movement = world::subtractVectors(interior.positionMeters, anchor.positionMeters);
    require(world::computeVectorLength(world::computeCrossProduct(movement, anchor.surfaceRay.value().direction)) > 0,
            "depth control must move off the original viewing ray");
    const auto reading = checked(inspect(source, interior));
    const auto fixed = checked(inspect(source, {interior.positionMeters}));
    const auto owner = checked(world::readPosition(source.matter, interior.positionMeters));
    require(
        reading.crossings.empty() && reading.material && owner.material &&
            reading.material->point == owner.material->point && reading.depthMeters == fixed.depthMeters &&
            reading.depthMeters.value_or(0) > 0,
        std::format("off-ray depth inherited {} surface crossings or changed S01 ownership", reading.crossings.size()));
    const auto restored = checked(inspect(source, checked(atDepth(source, interior, 0))));
    require(restored.positionMeters == anchor.positionMeters && restored.depthMeters == 0 &&
                restored.crossings == original.crossings && !restored.crossings.empty() && restored.material &&
                restored.material->point == original.material.value().point,
            "depth zero failed to restore the one-sided surface reading");
}
} // namespace

void checkViewControls() {
    using namespace planetView;
    const auto layers = simulation::test::separatedLayers();
    const auto matter = checked(world::makeMatterView(layers, 1, simulation::test::controlLayout));
    const auto reference = checked(world::measureSurfaceReference(matter));
    const auto mechanics = checked(
        simulation::gravity::assembleGravityField(matter->fields).and_then(simulation::gravity::gravityMechanics));
    const Source source{matter, {}, mechanics, reference};
    checkDepthAnchor(source);
    const View view{.latitudeRadians = std::numbers::pi / 2};
    const auto hit = checked(pick(source, view, 1, 0.5, 0.5));
    const auto surface = checked(inspect(source, hit));
    require(surface.crossings.size() == 4 && surface.material &&
                surface.material->point == surface.crossings[0].point && surface.depthMeters == 0 &&
                surface.ironMassPercent == 0 && !surface.state && !surface.liquidMassPercent,
            "a picked face must distinguish missing equilibrium, zero iron and zero depth");
    const View below{.latitudeRadians = -std::numbers::pi / 2};
    const auto lower = checked(pick(source, below, 1, 0.5, 0.5));
    const auto contact = checked(atDepth(source, lower, 0.25));
    const auto inward = checked(inspect(source, contact));
    const auto fixed = checked(inspect(source, {contact.positionMeters}));
    require(contact.positionMeters.coordinateZ == 0.25 && inward.crossings.empty() && !inward.material &&
                !fixed.material && !inward.depthMeters && !fixed.depthMeters,
            "the top of the lower layer must use fixed S01 vacuum ownership after a depth change");
    const auto gap = checked(inspect(source, checked(atDepth(source, hit, 0.375))));
    require(!gap.material && !gap.depthMeters && !gap.state && !gap.ironMassPercent && gap.signedHeightMeters < 0 &&
                gap.gravityMetersPerSecondSquared > 0,
            "negative height in a gap must not manufacture occupied matter or erase gravity");
    const auto buried = checked(inspect(source, checked(atDepth(source, hit, 0.125))));
    require(buried.material && buried.depthMeters, "lost the upper layer below its surface");
    compare(*buried.depthMeters, 0.125, "upper layer depth m", 8 * std::numeric_limits<double>::epsilon());
    require(!project(source, view, 1) && !pick(source, view, 1, -0.01, 0.5) && !atDepth(source, hit, -0.001) &&
                !atDepth(source, hit, 1),
            "accepted missing display values, invalid screen coordinates or invalid depth");

    const auto other = checked(world::makeMatterView(layers, 1, simulation::test::controlLayout));
    const Source foreign{other, {}, mechanics, checked(world::measureSurfaceReference(other))};
    const Source stale{matter, {}, mechanics, foreign.reference};
    require(!inspect(foreign, hit) && !inspect(stale, hit),
            "equal revision numbers must not permit mixing two planets");
}
} // namespace derivean::engine::test::planetChecks
