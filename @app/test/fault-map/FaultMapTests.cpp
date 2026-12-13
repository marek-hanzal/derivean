#include "FaultFixture.hpp"
#include "FaultTickChecks.hpp"
#include "GpuContractTests.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "fault-map/fn/FaultAppearance.hpp"
#include "globe/fn/ProjectOrbitalMapPoint.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {

bool verifyFaultInspector(const render::device::GraphicsDevice& graphicsDevice);

namespace {

constexpr unsigned width = 1440;
constexpr unsigned height = 900;
constexpr float aspectRatio = static_cast<float>(width) / height;
using Mode = engine::camera::OrbitalDiagnosticOverlayMode;

glm::dvec3 unitDirection(world::Vector3Double position) {
    return glm::normalize(glm::dvec3(position.coordinateX, position.coordinateY, position.coordinateZ));
}

bool sample(const OffscreenGpuReadbackTarget& target, const std::uint8_t* pixels,
            const engine::camera::CameraState& view, const simulation::planet::FaultTrace& trace, double fraction,
            glm::vec3 expected, bool onLine) {
    const auto projected =
        engine::globe::projectOrbitalMapPoint(view, aspectRatio, unitDirection(tracePosition(trace, fraction)));
    if (!projected) {
        std::fprintf(stderr, "Missing projection for #%u at %.3f\n", trace.markerIndex, fraction);
        return false;
    }
    // The projected date line can lie between the last covered pixel and
    // the first background pixel. Sample the inner side of the map edge.
    const auto horizontal = projected->x * width;
    const float span = view.orbitalFlatMapEnabled
                           ? engine::globe::computeOrbitalFlatMapScale(aspectRatio, view.orbitalFlatZoom).x
                           : 1.f;
    const auto column = static_cast<unsigned>(
        std::clamp(horizontal, 0.5f * width * (1.f - span) + 0.5f, 0.5f * width * (1.f + span) - 0.5f));
    const auto row = static_cast<unsigned>(projected->y * height);
    if (column >= width || row >= height) {
        return false;
    }
    const auto color = target.readRgb(pixels, column, row);
    // Even the thinnest trace covers at least half the nearest pixel on its
    // centerline. Permit subpixel blending, but require the right hue.
    const auto observed = glm::vec3(color[0], color[1], color[2]);
    const bool bright = glm::length(observed) > 140.f;
    const bool matches =
        onLine ? bright && glm::dot(glm::normalize(observed), glm::normalize(expected)) > 0.98f : !bright;
    if (!matches) {
        std::fprintf(stderr, "Trace #%u flat=%d at %.3f pixel (%u, %u) got %d,%d,%d expected %s\n", trace.markerIndex,
                     view.orbitalFlatMapEnabled, fraction, column, row, color[0], color[1], color[2],
                     onLine ? "stroke" : "background");
    }
    return matches;
}

} // namespace

bool verifyFaultMap(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::world;
    const auto planet = faultFixture();
    auto map = buildPlanetSessionMap(planet, 11, 1, 1, 750., Mode::Faults).value();
    const auto& survey = *planet.materials->faultSurvey;
    const auto crossing = survey.traces.front().cellIndex;
    if (!hasFaultSurvey(map) || survey.tracesByCell.at(crossing).size() != 2 || faultScaleMeters(survey) != 5.) {
        return false;
    }
    const auto layout = buildPreviewSpaceSkyLayout();
    auto* pipeline = acquireThermalGlobePipeline(graphicsDevice);
    SpaceSkyTextures sky;
    ThermalGlobeStorageBuffers buffers;
    OffscreenGpuReadbackTarget target;
    if (!pipeline || !sky.initialize(graphicsDevice) || !buffers.initialize(graphicsDevice) ||
        !target.initialize(graphicsDevice, width, height)) {
        return false;
    }
    double elapsedMilliseconds = 0.;
    const auto draw = [&](const engine::camera::CameraState& view, bool grid, const auto& verify) {
        auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (!commands) {
            return false;
        }
        if (!drawThermalGlobe(commands, target.colorTexture(), pipeline, sky, buffers, view, aspectRatio,
                              map.grid->planetRadiusMeters, layout, {}, &map, Mode::Faults, grid) ||
            !target.recordDownload(commands)) {
            SDL_CancelGPUCommandBuffer(commands);
            buffers.finishSubmission(false);
            return false;
        }
        bool submitted = false;
        const bool finished = target.submitAndWait(commands, &elapsedMilliseconds, &submitted);
        buffers.finishSubmission(submitted);
        const auto* pixels = finished ? target.mapPixels() : nullptr;
        if (!pixels) {
            return false;
        }
        const bool passed = verify(pixels);
        target.unmapPixels();
        return passed;
    };
    constexpr std::array expected{openFaultColor, slippedFaultColor, openSlippedFaultColor, closedFaultColor,
                                  openFaultColor};
    std::size_t checks = 0;
    for (std::size_t index = 0; index < survey.traces.size(); ++index) {
        const auto& trace = survey.traces.at(index);
        const auto radial = unitDirection(trace.frame.originMeters);
        engine::camera::CameraState view;
        view.orbitalDistanceUnits = 17.f;
        view.orbitalAzimuthRadians = std::atan2(radial.z, radial.x);
        view.orbitalElevationRadians = std::clamp(std::asin(radial.y), -1.48, 1.48);
        for (const bool flat : {false, true}) {
            view.orbitalFlatMapEnabled = flat;
            for (const bool grid : {false, true}) {
                if (!draw(view, grid, [&](const auto* pixels) {
                        for (int step = -10; step <= 10; ++step) {
                            // The crossing has only one visible color at its center.
                            if (std::abs(step) <= 1 && (index < 2 || (index == 2 && flat))) {
                                continue;
                            }
                            ++checks;
                            if (!sample(target, pixels, view, trace, step / 10., expected[index], true)) {
                                return false;
                            }
                        }
                        // Beyond both end rays the remainder of this column is not a fault.
                        return grid || (sample(target, pixels, view, trace, -1.32, {}, false) &&
                                        sample(target, pixels, view, trace, 1.32, {}, false));
                    })) {
                    return false;
                }
            }
        }
    }
    // Put the top pixel center exactly at the pole. Only the two
    // longitudes of this meridian should be bright in that row.
    engine::camera::CameraState flat;
    flat.orbitalFlatMapEnabled = true;
    const auto scale = engine::globe::computeOrbitalFlatMapScale(aspectRatio, 1.f);
    const auto northRow = static_cast<unsigned>(height * 0.5f * (1.f - scale.y));
    flat.orbitalFlatCenterLatitudeRadians =
        (0.5f * std::numbers::pi_v<float>)*(1.f - (1.f - (2.f * northRow + 1.f) / height) / scale.y);
    if (!draw(flat, false, [&](const auto* pixels) {
            unsigned bright = 0;
            for (unsigned column = 0; column < width; ++column) {
                bright += target.readRgb(pixels, column, northRow)[0] > 120;
            }
            if (bright < 2 || bright > 12) {
                std::fprintf(stderr, "Expected two polar strokes, got %u bright pixels in row %u\n", bright, northRow);
                return false;
            }
            return true;
        })) {
        return false;
    }
    flat.orbitalFlatCenterLatitudeRadians = 0.f;
    // Change only the global peak. A fixed opening now has half its
    // previous weight. Integrate the cyan stroke across one pixel column.
    const auto location = engine::globe::projectOrbitalMapPoint(
                              flat, aspectRatio, unitDirection(tracePosition(survey.traces.front(), 0.65)))
                              .value();
    const auto stroke = [&](double& total) {
        return draw(flat, false, [&](const auto* pixels) {
            const auto row = static_cast<unsigned>(location.y * height);
            for (auto sampleRow = row - 4; sampleRow <= row + 4; ++sampleRow) {
                total += target.readRgb(pixels, static_cast<unsigned>(location.x * width), sampleRow)[2];
            }
            return true;
        });
    };
    double before = 0., after = 0.;
    if (!stroke(before)) {
        return false;
    }
    auto rescaled = std::make_shared<simulation::planet::FaultSurvey>(survey);
    rescaled->traces.back().openingMeters = 10.;
    map.faultSurvey = std::move(rescaled);
    // One pixel of width is one blue stroke sample less the dark background.
    if (!stroke(after) || std::abs(before - after - 217.) > 5.) {
        std::fprintf(stderr, "Expected blue channel sum to fall by 217 ± 5, got %.1f\n", before - after);
        return false;
    }
    // Same grid, revision and inventory with a new immutable survey.
    // Drop old lines even after a cancelled staged copy.
    const auto replacement = std::make_shared<simulation::planet::FaultSurvey>();
    replacement->tracesByCell.resize(map.grid->totalCellCount);
    map.faultSurvey = replacement;
    if (matchesPlanetGeometry(planet, map)) {
        return false;
    }
    auto* cancelled = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (!cancelled) {
        return false;
    }
    const bool staged = buffers.prepareForMap(cancelled, &map, Mode::Faults);
    SDL_CancelGPUCommandBuffer(cancelled);
    buffers.finishSubmission(false);
    const auto checkOldTrace = [&](bool visible) {
        return draw(flat, false, [&](const auto* pixels) {
            return sample(target, pixels, flat, survey.traces.front(), 0.65, openFaultColor, visible);
        });
    };
    map.faultSurvey = planet.materials->faultSurvey;
    if (!staged || !checkOldTrace(true)) {
        return false;
    }
    map.faultSurvey = replacement;
    if (!checkOldTrace(false)) {
        return false;
    }
    auto damaged = std::make_shared<simulation::planet::FaultSurvey>(*replacement);
    damaged->tracesByCell.at(crossing).push_back(0);
    map.faultSurvey = std::move(damaged);
    if (checkOldTrace(false)) {
        return false;
    }
    std::printf("[fault-map] %zu samples across panels, pole, date line and crossings, cleared survey %.3f ms\n",
                checks, elapsedMilliseconds);
    return verifyFaultInspector(graphicsDevice) && verifyFaultTicks();
}

} // namespace derivean::application::test
