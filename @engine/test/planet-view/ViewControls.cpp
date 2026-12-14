#include "ViewChecks.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/ControlVolumes.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <numbers>

namespace derivean::engine::test::planetChecks {
void checkViewControls() {
    using namespace planetView;
    const auto layers = simulation::test::separatedLayers();
    const auto matter = checked(world::makeMatterView(layers, 1, simulation::test::controlLayout));
    const auto reference = checked(world::measureSurfaceReference(matter));
    const auto mechanics = checked(
        simulation::gravity::assembleGravityField(matter->fields).and_then(simulation::gravity::gravityMechanics));
    const Source source{matter, {}, mechanics, reference};
    const View view{.latitudeRadians = std::numbers::pi / 2};
    const auto hit = checked(pick(source, view, 1, 0.5, 0.5));
    const auto surface = checked(inspect(source, hit));
    require(surface.crossings.size() == 4 && surface.material &&
                surface.material->point == surface.crossings[0].point && surface.depthMeters == 0 &&
                surface.ironMassPercent == 0 && !surface.state && !surface.liquidMassPercent,
            "a picked face must distinguish missing equilibrium, zero iron and zero depth");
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
