#include "PlanetChecks.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "matter-section/fn/ReadSectionTrace.hpp"
#include "matter-sphere/fn/ReadMatterSphere.hpp"
#include "planet-run/InterfaceCube.hpp"
#include "planet-run/InterfaceVoxel.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <limits>
#include <numeric>
#include <ratio>
#include <set>

namespace derivean::engine::test::interaction {
namespace {
using planetChecks::checked;
using world::MatterView;
using world::Vector3Double;

constexpr Vector3Double interior{-2'496'000, 1'872'000, 2'340'000};
constexpr Vector3Double historicalCenter{-2'269'132.8125, 1'872'000, 2'340'000};
constexpr Vector3Double vacuum{7'504'000, 1'872'000, 2'340'000};

world::SpaceBox centeredCube(Vector3Double center, double halfWidthMeters) {
    const Vector3Double offset{halfWidthMeters, halfWidthMeters, halfWidthMeters};
    return {world::subtractVectors(center, offset), world::addVectors(center, offset)};
}

template <class Measurement> double medianMicroseconds(Measurement measure, std::size_t expectedCount) {
    constexpr std::size_t repetitions = 32;
    std::array<double, 7> batches{};
    for (double& batch : batches) {
        std::size_t count = 0;
        const auto started = std::chrono::steady_clock::now();
        for (std::size_t repetition = 0; repetition < repetitions; ++repetition) {
            count += measure();
        }
        const std::chrono::duration<double, std::micro> elapsed = std::chrono::steady_clock::now() - started;
        batch = elapsed.count() / repetitions;
        require(count == expectedCount * repetitions, "repeated planet measurement changed its result count");
    }
    std::ranges::sort(batches);
    return batches[batches.size() / 2];
}

std::set<std::uint32_t> occupiedPoints(const world::VolumeReading& volume) {
    std::set<std::uint32_t> points;
    for (const auto& contribution : volume.contributions) {
        if (contribution.occupiedCubicMeters > 0) {
            points.insert(contribution.point);
        }
    }
    return points;
}

void checkSection(const MatterView& view, Vector3Double center, double radiusMeters,
                  const std::set<std::uint32_t>& spherePoints) {
    const auto planeOrigin = world::subtractVectors(center, {radiusMeters / 2, 0, radiusMeters / 2});
    const auto section =
        checked(world::readExactSection(view, {planeOrigin, {radiusMeters, 0, 0}, {0, 0, radiusMeters}}));
    require(section.fields == view->fields, "planet section dropped its retained field identity");
    std::set<std::uint32_t> points;
    for (std::size_t index = 0; index < section.patches.size(); ++index) {
        const auto& patch = section.patches[index];
        // A vertex mean lies in the interior of a convex patch of positive area.
        world::SectionCoordinate midpoint{};
        for (const auto& vertex : patch.polygon) {
            midpoint.horizontal += vertex.horizontal / static_cast<double>(patch.polygon.size());
            midpoint.vertical += vertex.vertical / static_cast<double>(patch.polygon.size());
        }
        const auto trace = checked(world::readSectionTrace(section, index, midpoint));
        const auto position =
            world::addVectors(planeOrigin, {midpoint.horizontal * radiusMeters, 0, midpoint.vertical * radiusMeters});
        const auto point = checked(world::readPosition(view, position));
        require(point.material && point.sample && point.material->point == patch.point,
                std::format("planet section patch {} and its interior XYZ resolved different owners", patch.point));
        compare(trace.densityKilogramsPerCubicMeter, point.sample->densityKilogramsPerCubicMeter,
                "homogeneous section minus point density (kg/m³)");
        points.insert(patch.point);
    }
    require(std::ranges::includes(spherePoints, points), "sphere omitted a patch from its inscribed planet section");
    std::printf(" section=%zu", points.size());
}

std::set<std::uint32_t> checkSphere(const MatterView& view, Vector3Double center, double radiusMeters,
                                    const std::set<std::uint32_t>& expectedPoints, const char* site) {
    const auto sphere = checked(world::readMatterSphere(view, center, radiusMeters));
    std::set<std::uint32_t> points;
    for (const auto& hit : sphere.hits) {
        require(hit.positiveVolume && (points.empty() || *points.rbegin() < hit.point),
                std::format("{} radius {:.17g} m returned a tangent, duplicate or out-of-order owner {}", site,
                            radiusMeters, hit.point));
        points.insert(hit.point);
    }
    // These binary64 sites and power-of-two offsets have exact cube endpoints. The inner cube's corners
    // lie strictly within the sphere and the outer cube contains it along each coordinate axis.
    const auto inner = checked(world::readAnalyticVolume(view, centeredCube(center, radiusMeters / 2)));
    const auto outer = checked(world::readAnalyticVolume(view, centeredCube(center, radiusMeters)));
    require(inner.fields == view->fields && outer.fields == view->fields,
            "planet cubical checks lost immutable field identity");
    const auto innerPoints = occupiedPoints(inner);
    const auto outerPoints = occupiedPoints(outer);
    require(
        std::ranges::includes(points, innerPoints) && std::ranges::includes(outerPoints, points) &&
            std::ranges::includes(points, expectedPoints),
        std::format("{} radius {:.17g} m got {} positive-volume hits, independent cubes bound {} to {} and {} known "
                    "owners must be present",
                    site, radiusMeters, points.size(), innerPoints.size(), outerPoints.size(), expectedPoints.size()));
    const double sphereMicroseconds = medianMicroseconds(
        [&] {
            return checked(world::readMatterSphere(view, center, radiusMeters)).hits.size();
        },
        sphere.hits.size());
    std::printf(
        "planet %s | (%.17g, %.17g, %.17g) m radius %.5g m candidates=%zu hits=%zu positive=%zu inner=%zu outer=%zu "
        "sphere=%.3f us",
        site, center.coordinateX, center.coordinateY, center.coordinateZ, radiusMeters, sphere.candidates.size(),
        sphere.hits.size(), points.size(), innerPoints.size(), outerPoints.size(), sphereMicroseconds);
    checkSection(view, center, radiusMeters, points);
    std::putchar('\n');
    return points;
}

double checkContact(const MatterView& view, std::uint32_t owner, const std::set<std::uint32_t>& spherePoints,
                    Vector3Double center, double halfWidthMeters) {
    const auto box = centeredCube(center, halfWidthMeters);
    const auto reading = checked(world::readMatterContactsWithExactCentroids(view, owner, box));
    require(
        reading.fields == view->fields && reading.point == owner && reading.patches.size() == 1 &&
            reading.exactCentroidsMeters.size() == 1,
        std::format("planet crop half-width {:.17g} m expected one exact contact on owner {}", halfWidthMeters, owner));
    const auto& contact = reading.patches.front();
    require(contact.oppositePoint && spherePoints.contains(*contact.oppositePoint),
            std::format("planet crop half-width {:.17g} m missing opposite owner in sphere", halfWidthMeters));
    const double contactMicroseconds = medianMicroseconds(
        [&] {
            return checked(world::readMatterContactsWithExactCentroids(view, owner, box)).patches.size();
        },
        reading.patches.size());
    std::printf("planet contact | half-width %.5g m owners %u/%u shared %.17g m^2 exact contact %.3f us\n",
                halfWidthMeters, owner, *contact.oppositePoint, contact.areaSquareMeters, contactMicroseconds);
    return contact.areaSquareMeters;
}

void checkRebuild(const MatterView& view) {
    const auto rebuilt = checked(world::rebuildIndex(view, view->layout));
    require(rebuilt->entries == view->entries && rebuilt->fields == view->fields,
            "planet index rebuild changed entries or material identity");
    const double rebuildMicroseconds = medianMicroseconds(
        [&] {
            return checked(world::rebuildIndex(view, view->layout))->entries.size();
        },
        view->entries.size());
    std::printf("planet index | %zu references %zu index bytes rebuild %.3f us\n", view->entries.size(),
                world::indexStorageBytes(*view), rebuildMicroseconds);
}

std::uint32_t readOwner(const MatterView& view, Vector3Double center) {
    const auto point = checked(world::readPosition(view, center));
    require(point.fields == view->fields && point.material,
            std::format("planet reader found no owner at ({:.17g}, {:.17g}, {:.17g}) m", center.coordinateX,
                        center.coordinateY, center.coordinateZ));
    return point.material->point;
}

constexpr planetRun::Configuration configuration{42, 1, 14'415'511'680'000'000, 5};

void checkPublishedSample(const planetRun::Snapshot& snapshot) {
    const auto& sample = *snapshot.sample;
    const auto& view = sample.matter;
    planetChecks::checkTime(sample.time, configuration.targetStep, configuration.stepCount);
    require(snapshot.initialPointCount == 800 && view->fields->extents.size() >= snapshot.initialPointCount &&
                view->fields->revision == 6 && snapshot.motion && snapshot.motion->substeps > 0,
            "paused seed-42 planet does not match the S09h observation boundary");
    std::printf("planet | seed 42 initial=%zu active=%zu step 5 after five 10 s intervals revision=%llu elapsed=%s s\n",
                snapshot.initialPointCount, view->fields->extents.size(),
                static_cast<unsigned long long>(view->fields->revision), sample.time.elapsedSeconds.str().c_str());
    const auto interiorOwner = readOwner(view, interior);
    const auto box = planetChecks::interfaceVoxel(snapshot, interior);
    const auto lower = readOwner(view, box.lowerMeters);
    const auto upper = readOwner(view, {box.upperMeters.coordinateX, interior.coordinateY, interior.coordinateZ});
    const Vector3Double interfaceCenter{std::midpoint(box.lowerMeters.coordinateX, box.upperMeters.coordinateX),
                                        interior.coordinateY, interior.coordinateZ};
    require(interiorOwner == lower && lower != upper,
            std::format("S09h sites resolved interior {}, lower {}, upper {}, expected a first exit along +X",
                        interiorOwner, lower, upper));
    checkSphere(view, historicalCenter, 0.0625, {}, "historical 9c5ac263 site");
    require(checkSphere(view, interior, 0.0625, {interiorOwner}, "interior") == std::set{interiorOwner} &&
                checkSphere(view, vacuum, 0.5, {}, "vacuum").empty(),
            "sphere crosses outside its single-owner or vacuum control");
    checkRebuild(view);

    const auto refinement = checked(world::refineMatter(
        view, std::array{upper}, {view->fields->extents.size() + 3, 1e-10, interfaceCenter, {1, 1, 1}}));
    require(refinement.source == view && refinement.work.childrenValidated == 4,
            "S09h private split must refine four children from the same paused snapshot");
    std::printf("planet private split | children=%zu active=%zu candidate peak=%zu B\n",
                refinement.work.childrenValidated, refinement.matter->fields->extents.size(),
                refinement.work.peakCandidateBytes);
    checkRebuild(refinement.matter);
    for (const double radiusMeters : {0.0625, 0.5}) {
        const auto before = checkSphere(view, interfaceCenter, radiusMeters, {lower, upper}, "interface");
        const auto after = checkSphere(refinement.matter, interfaceCenter, radiusMeters, {lower}, "private refinement");
        require(before == std::set{upper, lower} && after.size() >= 2, "sphere lost an owner of the actual interface");
        const auto originalArea = checkContact(view, lower, before, interfaceCenter, radiusMeters);
        const auto refinedArea = checkContact(refinement.matter, lower, after, interfaceCenter, radiusMeters);
        // Both methods integrate the exact represented geometry. Only the final square roots can round differently.
        const auto expected = planetChecks::interfaceCube(
            view->fields->extents.at(lower), view->fields->extents.at(upper), interfaceCenter, radiusMeters);
        compare(originalArea, expected.areaSquareMeters, "S09h contact area (m²)",
                std::numeric_limits<double>::epsilon() * expected.areaSquareMeters);
        compare(refinedArea, originalArea, "private split contact area (m²)");
    }
}
} // namespace

bool checkPlanet() try {
    planetRun::PlanetRun run;
    planetChecks::accept(run.start(configuration));
    const auto status = planetChecks::settled(run, planetRun::Phase::paused, std::chrono::seconds{300});
    checkPublishedSample(*status.snapshot);
    require(run.read().snapshot == status.snapshot, "inspection or private split changed the paused planet");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "planet spatial interaction failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::interaction
