#include "material-geometry/fn/VolumeGeometry.hpp"
#include "mcp/fn/LocalTerrainTools.hpp"
#include "mcp/fn/PlanetViewTools.hpp"
#include "planet-restart/FinalIntervalControl.hpp"
#include "planet-restart/RestartFiles.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "ui/PlanetSetupTests.hpp"
#include "ui/Player.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <chrono>
#include <filesystem>

namespace derivean::application::test {
namespace {
using engine::planetRun::Phase;
using engine::test::planetChecks::checked;
using engine::test::planetChecks::settled;
using simulation::time::ExactSeconds;
using namespace std::chrono_literals;

// The test owns a fresh directory even when the binary runs alongside a player's saved planets.
class BoundaryDirectory final {
  public:
    BoundaryDirectory()
        : path(std::filesystem::path(".out") /
               std::format("day-boundary-{}", std::chrono::steady_clock::now().time_since_epoch().count())) {
        require(std::filesystem::create_directories(path), "could not isolate Day Time control");
    }

    ~BoundaryDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }

    BoundaryDirectory(const BoundaryDirectory&) = delete;
    BoundaryDirectory& operator=(const BoundaryDirectory&) = delete;

    const std::filesystem::path path;
};

void loadLastBoundary(PlanetControl& planet) {
    const auto terminal = engine::test::planetRestart::finalBoundaryControl(planet.read());
    const BoundaryDirectory directory;
    const PlanetSlotDirectories slots{directory.path, directory.path};
    engine::test::planetRestart::writeSave(checked(planetSlot(slots, {})),
                                           checked(engine::planetRestoration::encode(terminal)));
    planet.prepareStorage(slots);
    planet.loadPlanet().value();
    const auto deadline = std::chrono::steady_clock::now() + 30s;
    while (std::chrono::steady_clock::now() < deadline) {
        const auto identity = planet.pumpStorage();
        const auto status = planet.readWithStorage();
        require(status.operation.has_value(), "missing Day Time control load");
        if (status.operation->phase != engine::planetStorage::OperationPhase::pending) {
            require(status.operation->phase == engine::planetStorage::OperationPhase::succeeded &&
                        identity != terminal.runIdentity && status.run.snapshot &&
                        status.run.snapshot->sample->time == terminal.snapshot->sample->time && !planet.presented() &&
                        !planet.view().selection,
                    "failed to restore a fresh terminal run: " + status.operation->error);
            return;
        }
        std::this_thread::sleep_for(1ms);
    }
    throw std::runtime_error("terminal control load timed out");
}

engine::planetView::View checkDisplayedPick(PlanetControl& planet) {
    const auto* displayed = planet.presented();
    require(displayed && displayed->status.snapshot && displayed->aspectRatio == 1440.0 / 724,
            "expected the default globe at twice desktop density");
    const auto before = displayed->status.snapshot;
    const auto source = planetSource(*before);
    const auto approaching =
        checked(engine::planetView::pick(source, displayed->view, displayed->aspectRatio, 0.58, 0.2));
    const auto gap = world::subtractVectors(approaching.positionMeters,
                                            world::scaleVector(approaching.surfaceRay->direction, 0.0625));
    auto view = planet.view();
    view.selection = engine::planetView::Selection{gap};
    planet.setView(view).value();
    const auto empty = checked(planet.prepare());
    require(!empty->selection->material && !empty->view.selection->materialOrigin, "expected vacuum at formation");
    planet.advance(1).value();
    const auto after = settled(planet, Phase::paused, 30s).snapshot;
    view = planet.view();
    view.layer = engine::planetView::Layer::speed;
    planet.setView(view).value();
    const auto filled = checked(planet.prepare());
    require(filled->selection->material.has_value(), "seed 42 surface did not fill the half-voxel gap at 10 s");
    require(!filled->view.selection->materialOrigin && !filled->selection->trackedMaterial && !planet.publish(empty) &&
                planet.presented() == displayed,
            "a layer change started tracking a new occupant or published an obsolete frame");

    // The prepared image already shows revision 2. A click must use the still displayed revision 1.
    const auto surface = checked(engine::planetView::pick(source, displayed->view, displayed->aspectRatio, 0.4, 0.2));
    const auto original = checked(engine::planetView::inspect(source, surface));
    require(original.material && original.material->point == 163, "seed 42 surface control lost owner 163");
    // A control request stages its screen pick on a retained sample, separately from any displayed image.
    editPlanetView(planet, {{"screen", {0.4, 0.2}}}, before).value();
    const auto staged = checked(planet.prepare());
    require(staged->status.snapshot == after && staged->selection &&
                staged->selection->positionMeters == surface.positionMeters && !staged->selection->material &&
                staged->selection->trackedMaterial && staged->selection->trackedMaterial->point == 163 &&
                staged->selection->trackedMaterial->revision == 2 && staged->view.selection->materialOrigin &&
                staged->view.selection->materialOrigin->revision == 1,
            "a commit between a staged screen pick and setView replaced the picked owner");
    editPlanetView(planet, {{"zoom", 1.25}}, after).value();
    const auto zoomed = checked(planet.prepare());
    require(zoomed->view.zoom == 1.25 && zoomed->view.selection->materialOrigin &&
                zoomed->view.selection->materialOrigin->revision == 1 && zoomed->selection->trackedMaterial &&
                zoomed->selection->trackedMaterial->point == 163,
            "a camera-only control request discarded the displayed owner");
    planet.setView(filled->view).value();
    planet.pick(0.4, 0.2).value();
    const auto result = checked(planet.prepare());
    const auto& origin = result->view.selection->materialOrigin;
    const auto& current = result->selection->trackedMaterial;
    require(result->status.snapshot == after && result->selection->positionMeters == surface.positionMeters &&
                !result->selection->material && !result->selection->velocityMetersPerSecond && origin &&
                origin->revision == 1 && origin->point == 163 && current && current->revision == 2 &&
                current->point == origin->point && current->components == origin->components &&
                origin->centroidMeters == world::volumeCentroid(before->sample->matter->fields->extents.at(163)) &&
                current->centroidMeters == world::volumeCentroid(after->sample->matter->fields->extents.at(163)) &&
                origin->temperatureKelvin == before->material.at(163).temperatureKelvin &&
                current->temperatureKelvin == after->material.at(163).temperatureKelvin &&
                origin->centroidMeters != current->centroidMeters &&
                origin->temperatureKelvin != current->temperatureKelvin && !planet.publish(filled) &&
                planet.presented() == displayed,
            "the fixed site must be empty at 10 s while the displayed owner remains identifiable");
    return empty->view;
}

void checkRestoredBoundary(PlanetControl& planet, const engine::planetView::View& previousVacuum) {
    const auto previous = planet.read().snapshot;
    const auto previousMaterial = planet.view();
    loadLastBoundary(planet);
    const auto delayed = editPlanetView(planet, {{"screen", {0.4, 0.2}}}, previous);
    require(!delayed && delayed.error().contains("run has changed") && !planet.pick(0.4, 0.2) &&
                !planet.view().selection,
            "a delayed selection escaped into the restored run");
    require(!planet.setView(previousVacuum) && !planet.view().selection,
            "a previous run's empty site suppressed tracking in the restored run");
    require(!planet.setView(previousMaterial) && !planet.view().selection,
            "a previous run's material bookmark crossed the restore boundary");
}

void failDayInterval(PlanetControl& planet) {
    const auto start = planet.read();
    const auto revision = start.snapshot->sample->matter->fields->revision;
    planet.advanceDayTime(ExactSeconds{100000}, start.runIdentity, revision).value();
    const auto failed = settled(planet, Phase::failed, 30s);
    require(failed.snapshot == start.snapshot && !planet.advanceDayTime(ExactSeconds{1}) &&
                !planet.advanceDayTime(ExactSeconds{1}, start.runIdentity + 1, revision) &&
                !planet.advanceDayTime(ExactSeconds{1}, start.runIdentity, revision - 1),
            "failed interval changed the sample or admitted an unseen failure or unrelated boundary");
}
} // namespace

void verifyPlanetBoundaries(const Player& player) {
    const std::weak_ptr<const PlanetFrame> hidden = player.submit();
    player.planet.resizeViewport(player.desktop.widthPixels() - 1, player.desktop.heightPixels(), player.density);
    require(player.desktop.setupVisible() && !player.planet.presented() && !hidden.expired(),
            "a hidden submission released its frame when the preparation cache changed");
    player.update();
    auto& planet = player.planet;
    auto& play = ui::element(player.document, "play");
    require(play.IsVisible(true) && player.document.GetContext()->GetFocusElement() == &play,
            "The main menu opened without focus on Play");
    player.key(SDLK_RETURN);
    require(player.document.GetContext()->Update() && !player.desktop.setupVisible() && planet.playPending() &&
                planet.read().configuration == engine::planetRun::Configuration{} &&
                ui::element(player.document, "launch").IsVisible(true) &&
                ui::element(player.document, "launchTip").IsVisible(true) &&
                !ui::element(player.document, "header").IsVisible(true) &&
                !ui::element(player.document, "enterFlight").IsVisible(true) &&
                !ui::element(player.document, "timeline").IsVisible(true),
            "Enter did not start the default planet with its flight tip");
    player.refocus();
    for (const auto key : {SDLK_F, SDLK_V, SDLK_L}) {
        player.key(key);
        auto& feedback = ui::element(player.document, "feedback");
        require(player.document.GetContext()->Update() && planet.playPending() && !feedback.IsVisible(true),
                "A globe shortcut reached the pending Play screen: " + feedback.GetInnerRML());
    }
    // The socket keeps polling while a minimized window defers the first prepared view.
    const auto vacuum = editPlanetView(planet, {{"positionMeters", {0, 0, 30'000'000}}}, planet.read().snapshot);
    require(!vacuum && vacuum.error().contains("Play") && planet.playPending() && !planet.view().selection,
            vacuum ? "A vacuum selection preempted Play" : "Missing Play refusal for a globe edit: " + vacuum.error());
    const auto local = editLocalTerrain(planet, false, {{"positionMeters", {1.0, 2.0, -4.0}}});
    require(!local && local.error().contains("Play") && planet.playPending() && !planet.localTerrainActive() &&
                planet.flightError().empty(),
            local ? "A local view preempted Play" : "Missing Play refusal for a direct position: " + local.error());
    // A replacement command can arrive before the first sample is submitted.
    engine::planetRun::Configuration replacement;
    replacement.surfaceRefinements = 0;
    planet.start(replacement).value();
    const auto& globe = player.waitFor(0);
    require(!planet.playPending() && globe.projection && !globe.localTerrain && !globe.view.selection &&
                globe.status.configuration == replacement && !ui::element(player.document, "launch").IsVisible(true),
            "Play escaped into the replacement run");
    const auto previousVacuum = checkDisplayedPick(planet);
    player.key(SDLK_I);
    const auto& selected = player.update();
    require(selected.inspectorVisible &&
                ui::element(player.document, "readings").GetInnerRML().contains("Following volume 163 from revision 1"),
            "inspector lost the displayed owner in vacuum");

    checkRestoredBoundary(planet, previousVacuum);
    const auto terminal = planet.read();
    const auto step = terminal.configuration.stepCount;
    const auto initialSeconds = terminal.snapshot->sample->time.elapsedSeconds;
    player.waitFor(step);
    player.key(SDLK_G);
    require(player.document.GetContext()->GetFocusElement() != &ui::field(player.document, "destination"),
            "hidden destination has focus");
    player.press("enterDayTime");
    const auto checkClock = [&](const ExactSeconds& duration) {
        const auto& frame = player.waitFor(step);
        const auto& time = frame.status.snapshot->sample->time;
        require(time.mode == simulation::time::TimeMode::DayTime && time.elapsedSeconds == initialSeconds + duration &&
                    ui::element(player.document, "oneSecond").IsVisible(true) &&
                    ui::element(player.document, "goal").GetInnerRML() == "+" + duration.str() + " s" &&
                    ui::element(player.document, "age").GetInnerRML() == "4 568 000 000 yr",
                std::format("expected Day Time +{} s at the final Deep Time age", duration.str()));
    };
    checkClock(0);
    failDayInterval(planet);
    player.update();
    player.press("oneSecond");
    checkClock(1);
    player.press("oneSecond", 2);
    checkClock(1);
    failDayInterval(planet);
    const auto failed = planet.read();
    planet.advanceDayTime(ExactSeconds{1, 3}, failed.runIdentity, failed.snapshot->sample->matter->fields->revision)
        .value();
    checkClock(ExactSeconds{4, 3});
}
} // namespace derivean::application::test
