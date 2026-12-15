// 388 lines keep the S01 sampling and display comparisons for the same subpixel controls together.
#include "flight-terrain/FlightSubpixel.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace derivean::application::test::flightTerrain {
namespace {
using namespace subpixel;
constexpr int radius = 3;
using Strip = std::array<double, 2 * radius>;

Strip readStrip(const Image& image) {
    Strip result{};
    for (int column = 0; column < 2 * radius; ++column) {
        const auto color = pixel(image, drawable.leftPixels + middle - radius + column, drawable.topPixels + row);
        result[column] = decodedLuminance(color);
    }
    return result;
}

struct Reference {
    Strip visible{};
    Strip foreground{};
    double hidden = 0;
};

Reference integrate(const Source& source, const FlightView& view, int subdivisions) {
    Reference result;
    const double weight = 1. / (subdivisions * subdivisions);
    for (int column = 0; column < 2 * radius; ++column) {
        for (int vertical = 0; vertical < subdivisions; ++vertical) {
            for (int horizontal = 0; horizontal < subdivisions; ++horizontal) {
                const auto ray = checked(engine::camera::cameraRay(
                    view, (middle - radius + column + (horizontal + 0.5) / subdivisions) / drawable.widthPixels,
                    (row + (vertical + 0.5) / subdivisions) / drawable.heightPixels));
                const auto reading = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
                if (reading.crossings.empty()) {
                    continue;
                }
                const auto& first = reading.crossings.front();
                require(first.entering, "subpixel camera inside control matter");
                if (first.positionMeters.coordinateY >= 8192) {
                    result.visible[column] += weight;
                } else {
                    result.foreground[column] += weight;
                    if (reading.crossings.size() == 4) {
                        result.hidden += weight;
                    }
                }
            }
        }
    }
    return result;
}

struct Signal {
    double area = 0;
    double center = 0;
};

Signal measure(const Strip& values) {
    Signal signal;
    for (int column = 0; column < 2 * radius; ++column) {
        signal.area += values[column];
        signal.center += (column - radius + 0.5) * values[column];
    }
    // Compare pixel-centre moments of both images. An empty footprint has no position.
    signal.center = signal.area > 0 ? signal.center / signal.area : std::numeric_limits<double>::quiet_NaN();
    return signal;
}

// Both poses lie in tile 304. Only the gap between their crops intersects the native page.
template <typename Observe> void checkSeparatedCrops(const Observe& observe) {
    namespace detail = engine::terrainDetail;
    render::FlightCoveragePlan previous{};
    for (unsigned revision : {1U, 2U, 3U}) {
        ControlPoints points, cube;
        addBox(points, {1.5, 16, 1.5}, {6.5, 32, 6.5});
        engine::test::voxelControl::assignIron(points, 1800);
        // The third case has both solids in one snapshot, with no inherited support.
        std::vector<unsigned> offsets;
        for (unsigned pose : {1U, 2U}) {
            if (revision == pose || revision == 3) {
                const double shift = (pose - 1) * 80.;
                addBox(cube, {21.6 + shift, 2048, 105.6 - shift}, {26.4 + shift, 2049.2, 110.4 - shift});
                offsets.push_back((pose - 1) * 10);
            }
        }
        engine::test::voxelControl::assignIron(cube, 2700);
        points.append_range(cube);
        auto source = controlSource(points, revision);
        if (revision == 3) {
            ++source.revision.runIdentity;
        }
        const auto coverage = checked(buildCoverage(source));
        auto view = side(coverage, {});
        view.tangentHalfVertical = drawable.heightPixels / 512.;
        const auto selection = checked(detail::selectDetail(coverage, view));
        const engine::voxelGrid::VoxelIndex lower{0, 224, 0};
        require(std::ranges::contains(selection.surfaceTiles, lower), "missing native page between crops");
        const std::array tiles{
            std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, lower)))};
        const auto terrain =
            checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, nullptr, tiles));
        require(terrain->pages.size() == 1 && !terrain->pages.front().appearance->pageFaces.empty(),
                "empty wall between crops");
        previous = checked(render::planFlightCoverage(view, *terrain, {}, &previous));
        require(previous == checked(render::planFlightCoverage(view, *terrain, {}, &previous)),
                "paused split crops changed");
        if (revision == 3) {
            require(previous.departedTiles.empty() && previous.rectangles.size() == 2 && !previous.budgetExceeded,
                    "simultaneous cubes require two independent current crops");
        }
        for (const auto offset : offsets) {
            require(covers(previous, 271 + offset, 165 + offset) && covers(previous, 272 + offset, 165 + offset),
                    "native wall between disjoint crops suppressed the current cube");
        }
        observe(view, *terrain, fullPixel(coverage.source.material->back()), offsets);
    }
}

// Two stationary cubes fill the two-column grid. In a third column the moving
// cube leaves the middle tile to the plate, which needs its own historical crop.
void checkGridCapacity() {
    for (unsigned columns : {2U, 3U}) {
        render::FlightCoverageBudget budget{};
        budget.maximumGridTiles = columns;
        render::FlightCoveragePlan previous{};
        for (unsigned revision : {1U, 2U}) {
            ControlPoints points;
            addBox(points, {-512, 4096, -512}, {512, 4200, 512});
            for (unsigned tile : {0U, revision == 1 ? 1U : columns - 1}) {
                const double centerMeters = 8. * (16. * tile + 8. - 8. * columns);
                addBox(points, {centerMeters - 2.4, 2048, -2.4}, {centerMeters + 2.4, 2049.2, 2.4});
            }
            engine::test::voxelControl::assignIron(points, 2700);
            const auto coverage = checked(buildCoverage(controlSource(points, revision)));
            auto view = side(coverage, {});
            view.viewport = {0, 0, 16 * columns, 16};
            view.tangentHalfVertical = view.viewport.heightPixels / 512.;
            const auto terrain = prepare(coverage);
            previous = checked(render::planFlightCoverage(view, *terrain, budget, &previous));
            require(!previous.budgetExceeded && previous.currentTiles.size() == 2 &&
                        previous.rectangles.size() == (revision == 1 ? 2 : columns) && covers(previous, 24, 8) &&
                        previous == checked(render::planFlightCoverage(view, *terrain, budget, &previous)),
                    "redundant history consumed grid capacity");
        }
    }
}

// Two cubes share a sparse envelope in the left cell. With a native face
// in their gap they publish two pieces, which later depart together.
void checkSparseGrid(bool split) {
    namespace detail = engine::terrainDetail;
    render::FlightCoverageBudget budget{};
    budget.maximumGridTiles = 2;
    render::FlightCoveragePlan previous{};
    for (unsigned revision : {1U, 2U}) {
        ControlPoints points;
        addBox(points, {-512, 4096, -512}, {512, 4200, 512});
        if (revision == 1 || !split) {
            addBox(points, {-98.4, 2048, 29.6}, {-93.6, 2049.2, 34.4});
            addBox(points, {-34.4, 2048, -34.4}, {-29.6, 2049.2, -29.6});
        }
        if (revision == 1) {
            addBox(points, {61.6, 2048, -2.4}, {66.4, 2049.2, 2.4});
            if (split) {
                addBox(points, {-1, 27, -0.125}, {-0.875, 31, 0});
            }
        }
        engine::test::voxelControl::assignIron(points, 2700);
        const auto coverage = checked(buildCoverage(controlSource(points, revision)));
        auto view = side(coverage, {});
        view.viewport = {0, 0, 32, 16};
        view.tangentHalfVertical = view.viewport.heightPixels / 512.;
        auto terrain = prepare(coverage);
        if (split && revision == 1) {
            const auto selection = checked(detail::selectDetail(coverage, view));
            const engine::voxelGrid::VoxelIndex lower{-32, 224, -32};
            require(std::ranges::contains(selection.surfaceTiles, lower), "missing sparse grid page");
            const std::array tiles{
                std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, lower)))};
            terrain =
                checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, nullptr, tiles));
        }
        previous = checked(render::planFlightCoverage(view, *terrain, budget, &previous));
        require(!previous.budgetExceeded && previous.rectangles.size() == (split ? 3 : 2) && covers(previous, 4, 4) &&
                    covers(previous, 12, 12) && covers(previous, 24, 8) && covers(previous, 8, 8) == !split &&
                    previous == checked(render::planFlightCoverage(view, *terrain, budget, &previous)),
                "sparse or split support consumed another grid cell");
    }
}

double difference(const Strip& first, const Strip& second) {
    double sum = 0;
    for (std::size_t column = 0; column < first.size(); ++column) {
        sum += std::abs(first[column] - second[column]);
    }
    return sum;
}
} // namespace

void checkSubpixel(GraphicsDevice& graphics) {
    checkGridCapacity();
    checkSparseGrid(false);
    checkSparseGrid(true);
    checkSplitOwnership();
    checkPageAdmission([&](const Source& source, const FlightView& view, const render::FlightTerrain& before,
                           const render::FlightTerrain& after) {
        render::FlightCoverageBudget interrupted{};
        interrupted.maximumNativeBounds = 0;
        const auto empty = checked(render::planFlightCoverage(view, after, interrupted));
        require(empty.incompleteScan && empty.rectangles.empty() && empty.currentTiles.empty() &&
                    empty.departedTiles.empty(),
                "incomplete native scan issued history");
        const auto expected = measure(integrate(source, view, 20).visible);
        requireNear(expected.area, 0.36, 1e-12, "page admission S01 coverage");
        requireNear(measure(integrate(source, view, 1).visible).area, 0, 0, "page admission centre coverage");
        const auto initial = readStrip(renderImage(graphics, view, before, emissionOnly));
        const auto admitted = readStrip(renderImage(graphics, view, after, emissionOnly));
        const auto hot = fullPixel(source.material->back());
        const auto area = (admitted[1] + admitted[2]) / hot;
        std::printf("[flight-terrain] page admission before/after/S01 %.5f/%.5f/%.5f px^2\n",
                    (initial[1] + initial[2]) / hot, area, expected.area);
        requireNear(area, expected.area, 0.125, "page admission cube coverage");
        require(initial == admitted, "stationary distant light changed on off-axis page admission");
    });
    checkSeparatedCrops([&](const FlightView& view, const render::FlightTerrain& terrain, double hot,
                            const auto& offsets) {
        const auto image = renderImage(graphics, view, terrain, emissionOnly);
        const auto samples = readCoverage(graphics, view);
        // The 0.6 px face straddles a column boundary and spans two of four sample rows.
        for (const auto offset : offsets) {
            for (unsigned column : {271U, 272U}) {
                const auto color = pixel(image, column + offset, 165 + offset);
                const auto index =
                    (165 + offset - drawable.topPixels) * drawable.widthPixels + column + offset - drawable.leftPixels;
                require(samples.at(index) == 2, "split crop did not receive two of sixteen samples");
                requireNear(decodedLuminance(color) / hot, 2. / 16, 0.01,
                            "split crop hot area after display quantization");
            }
        }
    });
    for (double slope : {0., 0.125}) {
        checkNarrowFront(slope, [&](const FlightView& view, const render::FlightTerrain& terrain,
                                    const engine::planetRun::MaterialColumn& material, unsigned phase) {
            const auto image = renderImage(graphics, view, terrain, emissionOnly);
            const auto cold = pixel(image, drawable.leftPixels + middle, drawable.topPixels + 179);
            requireNear(decodedLuminance(cold), fullPixel(material.back()), 0.001, "cold screen linear Y");
            double minimum = 1, maximum = 0;
            const auto hot = fullPixel(material.front());
            for (int offset = -31; offset <= 30; ++offset) {
                if (offset == -4 || offset == 3) {
                    continue;
                }
                double area = 0;
                for (int line = 178; line <= 188; ++line) {
                    const auto sample = pixel(image, drawable.leftPixels + middle + offset, drawable.topPixels + line);
                    if (offset >= -3 && offset <= 2) {
                        requireSameColor(sample, cold, 0, "narrow front leaked through the screen");
                    } else {
                        area += decodedLuminance(sample) / hot;
                    }
                }
                if (offset < -4 || offset > 3) {
                    minimum = std::min(minimum, area);
                    maximum = std::max(maximum, area);
                }
            }
            std::printf(
                "[flight-terrain] narrow front slope %.3f phase %u | 54 open columns %.5f..%.5f px | 6 hidden\n", slope,
                phase, minimum, maximum);
            // 0.6 px spans two or three of four regularly spaced vertical samples.
            require(minimum >= 0.48 && maximum <= 0.77, "narrow front missing or outside 4x4 coverage");
        });
    }
    constexpr int turn = 16;
    std::vector<Image> outward;
    Image background{nullptr, SDL_DestroySurface};
    std::optional<Coverage> coverage;
    std::shared_ptr<const render::FlightTerrain> terrain;
    Signal previous = measure({}), previousReference = measure({});
    unsigned dropouts = 0, leaks = 0, reversals = 0;
    double foregroundError = 0;
    double minimumUncovered = 1, maximumUncovered = 0;
    double worstArea = 0, worstPosition = 0, worstQuadrature = 0;
    for (int frame = -1; frame <= 2 * turn + 1; ++frame) {
        const int phase = turn - std::abs(frame - turn);
        const auto center = phase < 0 ? std::nullopt : std::optional{phase * 0.25 - 2};
        const auto source = scene(frame + 2, center);
        coverage = checked(buildCoverage(source, coverage ? &*coverage : nullptr));
        terrain = prepare(*coverage, nullptr, terrain.get());
        auto view = side(*coverage, {});
        view.tangentHalfVertical = drawable.heightPixels / 512.;
        const auto coarse = integrate(source, view, 16);
        const auto fine = integrate(source, view, 20);
        const auto expected = measure(fine.visible);
        const auto single = measure(integrate(source, view, 1).visible);
        const double quadrature = difference(coarse.visible, fine.visible);
        worstQuadrature = std::max(worstQuadrature, quadrature);
        // All near-face edges lie on twentieth-pixel boundaries. Perspective adds under
        // 2.3 * 19.2 / 8192 px horizontally and 0.8 * 19.2 / 8192 vertically, below half a cell.
        requireNear(expected.area + fine.hidden, center ? 0.36 : 0, 1e-12,
                    "S01 projected cube including hidden area (px^2)");
        requireNear(measure(fine.foreground).area, 1.2, 1e-12, "S01 foreground coverage (px^2)");
        auto image = renderImage(graphics, view, *terrain, emissionOnly);
        if (!center) {
            if (!background) {
                background = std::move(image);
                const double cold = fullPixel(source.material->at(0));
                auto observed = readStrip(background);
                for (auto& sample : observed) {
                    sample /= cold;
                }
                foregroundError = difference(observed, fine.foreground);
                std::printf("[flight-terrain] subpixel foreground observed/S01 %.5f/%.5f px^2\n",
                            measure(observed).area, measure(fine.foreground).area);
            } else {
                requireSameImage(background, image);
            }
            continue;
        }
        const double hot = fullPixel(source.material->back());
        // The moving volume only replaces vacuum in the first-crossing integral. Subtract
        // the stationary foreground in linear light to isolate its visible contribution.
        Strip observed = readStrip(image);
        const Strip baseline = readStrip(background);
        for (std::size_t column = 0; column < observed.size(); ++column) {
            observed[column] = (observed[column] - baseline[column]) / hot;
        }
        const auto actual = measure(observed);
        if (fine.hidden == 0) {
            minimumUncovered = std::min(minimumUncovered, actual.area);
            maximumUncovered = std::max(maximumUncovered, actual.area);
        }
        const double error = difference(observed, fine.visible);
        worstArea = std::max(worstArea, error);
        const double advance = actual.center - previous.center;
        const double referenceAdvance = expected.center - previousReference.center;
        if (expected.area > 0) {
            if (!(actual.area > 0)) {
                ++dropouts;
            } else {
                worstPosition = std::max(worstPosition, std::abs(actual.center - expected.center));
                if (previousReference.area > 0 && previous.area > 0 && std::abs(referenceAdvance) > 0.25 &&
                    advance * referenceAdvance <= 0) {
                    ++reversals;
                }
            }
        } else {
            if (error != 0) {
                ++leaks;
            } else {
                requireSameImage(background, image);
            }
        }
        std::printf("[flight-terrain] subpixel revision %d x %.2f | area observed/S01 %.5f/%.5f hidden %.4f "
                    "centre-only %.0f quadrature %.5f px^2 | centroid %.4f/%.4f dx %.4f/%.4f px | linear Y %.6f/%.6f\n",
                    frame + 2, *center, actual.area, expected.area, fine.hidden, single.area, quadrature, actual.center,
                    expected.center, advance, referenceAdvance, actual.area * hot, expected.area * hot);
        previous = actual;
        previousReference = expected;
        if (frame == 2 || frame == 4) {
            requireSameImage(image, renderImage(graphics, view, *terrain, emissionOnly));
        }
        if (frame <= turn) {
            outward.push_back(std::move(image));
        } else {
            requireSameImage(outward[phase], image);
        }
    }
    std::printf("[flight-terrain] subpixel | %u dropouts, %u leaks, %u stalled/reversed | worst area %.5f "
                "quadrature %.5f px^2 position %.5f px | unoccluded range %.5f..%.5f px^2\n",
                dropouts, leaks, reversals, worstArea, worstQuadrature, worstPosition, minimumUncovered,
                maximumUncovered);
    require(dropouts == 0 && leaks == 0 && reversals == 0, "subpixel visibility or direction disagrees with S01");
    // Reserve one eighth of a pixel's area across the moving strip (one per static edge).
    // This admits 0.25 or 0.4375 for 0.36, rejects half/double brightness and counts both
    // omitted and misplaced light. Keep position error below the 0.25 px input increment.
    requireNear(foregroundError, 0, 0.25, "subpixel foreground coverage at two edges (px^2)");
    requireNear(worstArea, 0, 0.125, "subpixel absolute coverage error (px^2)");
    requireNear(maximumUncovered - minimumUncovered, 0, 0.125, "subpixel modulation without occlusion (px^2)");
    requireNear(worstPosition, 0, 0.2, "subpixel centroid error (px)");
}
} // namespace derivean::application::test::flightTerrain
