#include "ViewChecks.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/ControlVolumes.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-view/fn/Camera.hpp"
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

void checkSectionTargets(const planetView::Source& source, const planetView::View& full, double aspectRatio) {
    using namespace planetView;
    auto zoomed = full;
    zoomed.section->zoom = 4;
    adjustSectionZoom(source, full, zoomed);
    const auto camera = checked(makeCamera(source, zoomed, aspectRatio));
    require(zoomed.section->offsetMeters.vertical > camera.heightMeters / 2, "center should start outside the cut");
    auto clicked = zoomed;
    clicked.selection = checked(pick(source, zoomed, aspectRatio, 0.5, 0.5));
    adjustSectionZoom(source, zoomed, clicked);
    require(!clicked.selection->surfaceRay && clicked.section->offsetMeters == zoomed.section->offsetMeters,
            "a click on the enlarged cut moved the camera");

    const auto center = source.reference.centerOfMassMeters;
    auto button = *clicked.selection;
    button.centerDirection = world::normalizeVector(world::subtractVectors(button.positionMeters, center));
    button.positionMeters = center;
    const auto opposite = world::addVectors(center, world::scaleVector(camera.up, -0.25));
    for (const auto& target : {button, Selection{center}, Selection{opposite}}) {
        auto edited = clicked;
        edited.selection = target;
        edited.section = checked(makeSection(source, edited, edited.section->angleRadians));
        adjustSectionZoom(source, clicked, edited);
        const auto frame = checked(makeCamera(source, edited, aspectRatio));
        const auto relative = world::subtractVectors(target.positionMeters, frame.centerMeters);
        require(std::abs(world::computeDotProduct(relative, frame.right)) <= frame.widthMeters / 2 &&
                    std::abs(world::computeDotProduct(relative, frame.up)) <= frame.heightMeters / 2,
                std::format("explicit target outside the cut at offset {} m", edited.section->offsetMeters.vertical));
    }
}

void checkQuarterTurn(const planetView::Source& source, planetView::View view) {
    using namespace planetView;
    constexpr double quarter = std::numbers::pi / 2;
    constexpr double beyond = quarter + std::numbers::pi / 12;
    const auto original = *view.section;
    const auto camera = checked(makeCamera(source, view, 1));
    const auto direct = checked(makeSection(source, view, beyond));
    view.section = checked(makeSection(source, view, quarter));
    const auto turned = checked(makeCamera(source, view, 1));
    compare(world::computeDotProduct(turned.towardCamera, camera.towardCamera), 0,
            "normal dot product after a quarter turn", 64 * std::numeric_limits<double>::epsilon());
    const auto continued = checked(makeSection(source, view, beyond));
    require(continued.right == direct.right && continued.up == direct.up,
            "continuing past a quarter turn switched the section pivot");
    for (const auto& intermediate : {*view.section, continued}) {
        view.section = intermediate;
        const auto restored = checked(makeSection(source, view, original.angleRadians));
        require(restored.right == original.right && restored.up == original.up &&
                    restored.offsetMeters == original.offsetMeters,
                std::format("return from {} radians changed the original section", intermediate.angleRadians));
    }
}

void checkSectionPivots(const planetView::Source& source) {
    using namespace planetView;
    const auto center = source.reference.centerOfMassMeters;
    const world::Vector3Double tilted{-0.6 * std::cos(0.5), -0.8 * std::cos(0.5), std::sin(0.5)};
    View view;
    view.selection = Selection{world::addVectors(center, tilted)};
    view.section = checked(makeSection(source, view, 0));
    const auto camera = checked(makeCamera(source, view, 1));
    // Length 65 epsilons of the enclosing radius, but only 60 perpendicular to the plane.
    const double spacingMeters = std::numeric_limits<double>::epsilon() * camera.depthMeters / 4;
    const auto radius = world::addVectors(world::scaleVector(camera.towardCamera, 60 * spacingMeters),
                                          world::scaleVector(camera.right, 25 * spacingMeters));
    view.selection = Selection{world::addVectors(center, radius)};
    checkQuarterTurn(source, view);
    // The default +Z at C lies in the cut only after a quarter turn.
    view.selection = Selection{center};
    checkQuarterTurn(source, view);
}

void checkOffsetSection(const planetView::Source& source) {
    using namespace planetView;
    constexpr double aspectRatio = 1.6;
    View view{.latitudeRadians = std::numbers::pi / 2 - 0.25};
    view.selection = checked(pick(source, view, aspectRatio, 0.53, 0.44));
    view.section = checked(makeSection(source, view, 0.75));
    const auto full = view;
    checkSectionTargets(source, full, aspectRatio);
    view.section->zoom = 2;
    adjustSectionZoom(source, full, view);
    const auto initial = *view.section;
    const auto camera = checked(makeCamera(source, view, aspectRatio));
    require(initial.offsetMeters.vertical > 0, "near-center pick requires a displaced section");
    const double centerVertical = 0.5 + initial.offsetMeters.vertical / camera.heightMeters;
    const double centerHorizontal = 0.5 - initial.offsetMeters.horizontal / camera.widthMeters;
    const auto center = source.reference.centerOfMassMeters;
    const auto picked = checked(pick(source, view, aspectRatio, centerHorizontal, centerVertical));
    require(picked.positionMeters == center && picked.anchorMeters == center && picked.centerDirection == camera.up,
            "a pick at the projected center must select C exactly and retain screen up");
    const auto nearby =
        centerHorizontal + 32 * std::numeric_limits<double>::epsilon() * camera.depthMeters / camera.widthMeters;
    const auto neighbor = checked(pick(source, view, aspectRatio, nearby, centerVertical));
    require(neighbor.positionMeters != center &&
                neighbor.positionMeters == imagePosition(camera, nearby, centerVertical),
            "center rounding moved a separate screen pick");
    auto explicitSite = center;
    explicitSite.coordinateX = std::nextafter(center.coordinateX, 1.);
    require(checked(inspect(source, {explicitSite})).positionMeters == explicitSite,
            "center rounding moved a direct XYZ measurement");
    auto invalid = view;
    invalid.section->rotation.value().up = {};
    require(!makeSection(source, invalid, 0), "accepted a degenerate starting plane for a return turn");
    for (double horizontal : {centerHorizontal, centerHorizontal + 0.0001}) {
        view.selection = checked(pick(source, view, aspectRatio, horizontal, centerVertical));
        const auto position = view.selection->positionMeters;
        for (double turn : {0., std::numbers::pi / 12}) {
            view.section = checked(makeSection(source, view, initial.angleRadians + turn));
            if (turn != 0) {
                require(view.section->right != initial.right || view.section->up != initial.up,
                        "near-center selection blocked a section turn");
                view.section = checked(makeSection(source, view, initial.angleRadians));
            }
            require(view.section->right == initial.right && view.section->up == initial.up &&
                        view.section->offsetMeters == initial.offsetMeters &&
                        checked(inspect(source, *view.selection)).positionMeters == position,
                    std::format("pick ({}, {}) changed the section or XYZ after turning by {} rad and back", horizontal,
                                centerVertical, turn));
        }
    }
    const auto offPlane =
        world::addVectors(source.reference.centerOfMassMeters, world::scaleVector(camera.towardCamera, 1e-7));
    view.selection = Selection{offPlane};
    view.section = checked(makeSection(source, view, initial.angleRadians));
    const auto redirected = checked(makeCamera(source, view, aspectRatio));
    const auto direction =
        world::normalizeVector(world::subtractVectors(offPlane, source.reference.centerOfMassMeters));
    compare(world::computeDotProduct(redirected.towardCamera, direction), 0,
            "redirected section normal against selected direction", 64 * std::numeric_limits<double>::epsilon());
}
} // namespace

void checkViewControls() {
    checkNeighborhoods();
    checkMotionReadings();
    using namespace planetView;
    const auto layers = simulation::test::separatedLayers();
    const auto matter = checked(world::makeMatterView(layers, 1, simulation::test::controlLayout));
    const auto reference = checked(world::measureSurfaceReference(matter));
    const auto mechanics = checked(
        simulation::gravity::assembleGravityField(matter->fields).and_then(simulation::gravity::gravityMechanics));
    const Source source{matter, {}, mechanics, reference};
    checkDepthAnchor(source);
    checkOffsetSection(source);
    checkSectionPivots(source);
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
