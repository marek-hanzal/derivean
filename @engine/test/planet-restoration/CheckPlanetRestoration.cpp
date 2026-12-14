#include "planet-restoration/CheckPlanetRestoration.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-restoration/fn/RestoreInventory.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <limits>
#include <memory>
#include <string_view>
#include <utility>

namespace derivean::engine::test {
namespace {
bool rejects(const planetArchive::Archive& archive, std::string_view expectedReason, std::uint64_t identity = 2) {
    const auto bytes = planetArchive::encodeArchive(archive);
    if (!bytes) {
        std::fprintf(stderr, "S09a restore fixture failed | %s\n", bytes.error().c_str());
        return false;
    }
    const auto result = planetRestoration::decode(*bytes, identity);
    if (result || !result.error().contains(expectedReason)) {
        std::fprintf(stderr, "S09a restore expected '%.*s' | got %s\n", static_cast<int>(expectedReason.size()),
                     expectedReason.data(), result ? "successful publication candidate" : result.error().c_str());
        return false;
    }
    return true;
}
} // namespace

bool checkPlanetRestoration() {
    namespace time = simulation::time;
    const std::array components{world::ComponentMass{simulation::thermodynamics::ironComponent, 8e18}};
    // Positive finite S01 inventory at 8000 kg/m³, but 10^18 J/kg far exceeds the S04 energy range.
    const simulation::hydrostatic::GeometryLayer shell{components, 1e15, 8e36};
    const std::array shells{shell, shell, shell, shell};
    const auto geometry = simulation::hydrostatic::buildHydrostaticGeometry(shells, 0, 0);
    if (!geometry) {
        std::fprintf(stderr, "S09a restore geometry fixture failed | %s\n", geometry.error().reason.c_str());
        return false;
    }
    const auto fields = world::assembleMaterialFields(geometry->points, 1);
    if (!fields) {
        std::fprintf(stderr, "S09a restore inventory fixture failed | %s\n", fields.error().c_str());
        return false;
    }
    const planetArchive::Archive archive{
        {1, 42, 1, 0}, *fields, time::deepTimeBoundary(0, 16).value(), geometry->layerByPoint, {}};
    auto missingInitializationVersion = archive;
    missingInitializationVersion.metadata.initializationVersion = 0;
    const auto unsupportedRefinement =
        planetRestoration::checkShellMapping({}, {}, std::numeric_limits<unsigned>::max());
    if (unsupportedRefinement || !unsupportedRefinement.error().contains("Unsupported surface refinement")) {
        std::fputs("S09a restore shell mapping accepted an unsupported refinement or reported the wrong error\n",
                   stderr);
        return false;
    }
    auto wrongLayer = archive;
    wrongLayer.layerByPoint[20] = 2;
    auto wrongLink = archive;
    auto wrongLinkFields = std::make_shared<world::MaterialFields>(**fields);
    std::swap(wrongLinkFields->extents[20], wrongLinkFields->extents[21]);
    wrongLink.matter = std::move(wrongLinkFields);
    auto wrongResolution = archive;
    wrongResolution.metadata.surfaceRefinements = 1;
    auto wrongRevision = archive;
    wrongRevision.time = time::deepTimeBoundary(1, 16).value();
    auto wrongDayTime = archive;
    auto wrongDayFields = std::make_shared<world::MaterialFields>(**fields);
    wrongDayFields->revision = 17;
    wrongDayTime.matter = std::move(wrongDayFields);
    const auto dayStart = time::enterDayTime(time::deepTimeBoundary(16, 16).value()).value();
    wrongDayTime.time = time::prepareDayTimeSample(dayStart, time::ExactSeconds{1, 128}).value().after;
    auto exhaustedIdentity = archive;
    exhaustedIdentity.metadata.originRunIdentity = std::numeric_limits<std::uint64_t>::max();

    const std::array rejected{
        rejects(missingInitializationVersion, "Missing planet initialization version"),
        rejects(wrongLayer, "Invalid shell 1 reference"),
        rejects(wrongLink, "Invalid shell 1 face 0 links"),
        rejects(wrongResolution, "requires 800 S01 points"),
        rejects(wrongRevision, "Matter revision precedes"),
        rejects(wrongDayTime, "Matter revision and S03 elapsed time disagree"),
        rejects(exhaustedIdentity, "Planet run identity exhausted", exhaustedIdentity.metadata.originRunIdentity),
        rejects(archive, "S04 shell 0"),
    };
    const bool accepted = std::ranges::all_of(rejected, std::identity{});
    if (accepted) {
        std::puts(
            "S09a | restoration rejects invalid provenance, resolution, shell links, clock, identity and S04 energy");
    }
    return accepted;
}
} // namespace derivean::engine::test
