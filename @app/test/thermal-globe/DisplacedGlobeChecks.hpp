#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "planet-surface-navigation/fn/PickMapDestination.hpp"
#include "planet-surface/MaterialMapFixture.hpp"
#include "thermal-globe/GlobeProjectionChecks.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test {

template <typename Draw, typename Read, typename Unmap>
bool verifyDisplacedGlobe(std::uint32_t width, std::uint32_t height, const Draw& draw, const Read& read,
                          const Unmap& unmap) {
    using namespace render::world;
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    const auto grid = buildGlobeTestGrid(world::planetPanelWidth);
    const auto stock = materialMapFixture(grid);
    constexpr double displacement = 41'000.;
    auto raised = std::make_shared<world::MaterialInventory>(*stock);
    auto& offsets = raised->surfaceDisplacementsMeters;
    for (const auto& direction : grid->cellDirections) {
        offsets.push_back(direction.coordinateZ < 0. ? displacement : -displacement);
    }
    const auto projection = [&](const auto& inventory) {
        return buildPlanetSurfaceMap(grid, 27, 1, 1, {}, inventory);
    };
    const auto sphere = projection(stock);
    auto relief = projection(raised);
    if (!sphere.grid || !relief.grid) {
        return false;
    }
    engine::camera::CameraState camera{};
    camera.orbitalAzimuthRadians = camera.orbitalElevationRadians = 0.f;
    camera.orbitalUnlitEnabled = true;
    const auto aspect = static_cast<float>(width) / height;
    const auto pick = [&](const PlanetSurfaceMap& map, std::uint32_t column, std::uint32_t row) {
        const glm::vec2 pixel{(column + .5f) / width, (row + .5f) / height};
        return pickMapDestination(camera, pixel, aspect, map.inventory.get());
    };
    // A tangent to a circle of radius r viewed from d projects to focalLength * r / sqrt(d²-r²).
    const auto edge = [&](double shift) {
        const auto radius = engine::globe::orbitalGlobeRenderRadius * (1. + shift / grid->planetRadiusMeters);
        const auto distance = camera.orbitalDistanceUnits;
        const double focal = .5 * height / std::tan(.5 * camera.verticalFieldOfViewRadians);
        return focal * radius / std::sqrt(distance * distance - radius * radius);
    };
    const auto right = static_cast<std::uint32_t>(.5 * (width + edge(0.) + edge(displacement)));
    const auto left = static_cast<std::uint32_t>(.5 * (width - edge(0.) - edge(-displacement)));
    const auto middle = height / 2;
    if (pick(sphere, right, middle) || !pick(relief, right, middle) || !pick(sphere, left, middle) ||
        pick(relief, left, middle)) {
        std::fprintf(stderr, "Expected outward limb on right and inward on left at columns %u and %u\n", right, left);
        return false;
    }
    for (auto mode : {Mode::NaturalSurface, Mode::SurfaceHeight}) {
        if (!draw(camera, sphere, false, mode)) {
            return false;
        }
        const auto sky = read(right, middle);
        const auto rock = read(left, middle);
        unmap();
        if (!draw(camera, relief, false, mode)) {
            return false;
        }
        const auto changed = read(right, middle) != sky && read(left, middle) != rock;
        unmap();
        if (!changed) {
            std::fprintf(stderr, "Globe limb unchanged for layer %u\n", static_cast<unsigned>(mode));
            return false;
        }
    }

    auto alternating = std::make_shared<world::MaterialInventory>(*raised);
    for (std::size_t cell = 0; cell < offsets.size(); ++cell) {
        alternating->surfaceDisplacementsMeters[cell] = cell % 2 == 0 ? displacement : -displacement;
    }
    relief = projection(alternating);
    encodeGlobeCellIndices(relief);
    std::size_t checked = 0, changed = 0, errors = 0;
    for (const double azimuth : {.55, 2.1, -1.35}) {
        camera.orbitalAzimuthRadians = azimuth;
        camera.orbitalElevationRadians = .34f;
        if (!draw(camera, relief, false, Mode::CellArea)) {
            return false;
        }
        // Keep clear of the antialiased limb and the polar guide. Count wall hits too.
        for (auto row = middle - 210; row <= middle + 210; row += 27) {
            for (auto column = width / 2 - 200; column <= width / 2 + 200; column += 26) {
                const auto hit = pick(relief, column, row);
                const auto control = pick(sphere, column, row);
                if (!hit || !control) {
                    unmap();
                    return false;
                }
                const auto cell = world::locateSurfaceCell(*grid, {hit->x, hit->y, hit->z});
                const auto plain = world::locateSurfaceCell(*grid, {control->x, control->y, control->z});
                const auto pixel = read(column, row);
                const auto rendered = static_cast<std::uint32_t>(pixel[0] | (pixel[1] << 8) | (pixel[2] << 16));
                ++checked;
                changed += cell != plain;
                if (cell != rendered && ++errors < 5) {
                    std::fprintf(stderr, "At azimuth %.2f pixel %u,%u picked %u, rendered %u, sphere %u\n", azimuth,
                                 column, row, cell, rendered, plain);
                }
            }
        }
        unmap();
    }
    std::printf("[globe-height] ±41000 m limb, 3 views, %zu/%zu exact picks, %zu changed from sphere\n",
                checked - errors, checked, changed);
    return !errors && changed > 0;
}

} // namespace derivean::application::test
