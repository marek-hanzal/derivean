#include "volcanism/fn/VolcanicAsh.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

namespace derivean::volcanism {
namespace {

constexpr double Pi = std::numbers::pi;
constexpr double Circle = 2.0 * Pi;
constexpr double FinestSpacing = 128.0;
constexpr double RadiusSq = geometry::PlanetRadius * geometry::PlanetRadius;
constexpr int PageWidth = int(weather::VolcanicFallPageWidth);

struct Ring {
    int columns{};
    double longitudeStep{}, cosLatitude{}, sinLatitude{}, area{};
};

double positiveLon(double radians) {
    return radians < 0.0 ? radians + Circle : radians;
}

Ring ring(int row, double latitudeStep) {
    const double latitude = (double(row) + 0.5) * latitudeStep - 0.5 * Pi;
    double sinLat, cosLat;
    core::exact::sincos(latitude, sinLat, cosLat);
    const int columns = std::max(1, int(std::ceil(Circle * cosLat / latitudeStep)));
    const double longitudeStep = Circle / columns;
    const double area = RadiusSq * longitudeStep * cosLat * (2.0 * core::exact::sin(0.5 * latitudeStep));
    return {columns, longitudeStep, cosLat, sinLat, area};
}

int rowsOn(size_t level) {
    return int(std::ceil(Pi * geometry::PlanetRadius / (FinestSpacing * double(size_t{1} << level))));
}

uint64_t pageKey(int row, int col) {
    return (uint64_t(row / PageWidth) << 32) | uint32_t(col / PageWidth);
}

size_t slot(int row, int col) { return size_t((row % PageWidth) * PageWidth + col % PageWidth); }

double at(const weather::VolcanicFallLevel& field, int row, int col) {
    const auto page = field.pages.find(pageKey(row, col));
    return page != field.pages.end() ? page->second->doseKgM2[slot(row, col)] : 0.0;
}

double sampleRing(const weather::VolcanicFallLevel& field, int row, double lon, const Ring& r) {
    const double fractional = lon / r.longitudeStep - 0.5;
    const double whole = std::floor(fractional);
    const int left = (int(whole) + r.columns) % r.columns;
    return std::lerp(at(field, row, left), at(field, row, (left + 1) % r.columns), fractional - whole);
}

void add(weather::VolcanicFallLevel& field, int row, int col, double load) {
    auto& page = field.pages[pageKey(row, col)];
    if (!page) page = std::make_shared<weather::VolcanicFallPage>();
    else if (page.use_count() > 1) page = std::make_shared<weather::VolcanicFallPage>(*page);
    page->doseKgM2[slot(row, col)] += load;
}

} // namespace

void recordVolcanicFall(weather::VolcanicAir& volcanic, geometry::Vec3 dir, double sigma, double mass) {
    if (!(mass > 0.0) || !(sigma >= FinestSpacing)) return;
    size_t level = 0;
    while (level + 1 < weather::VolcanicFallLevels && FinestSpacing * double(size_t{2} << level) <= 0.75 * sigma) ++level;
    const int rows = rowsOn(level);
    const double latitudeStep = Pi / rows;
    const double chord = AshKernelExtent * sigma;
    const double cap = 2.0 * core::exact::asin(std::min(1.0, chord / (2.0 * geometry::PlanetRadius)));
    const double cosCap = 1.0 - chord * chord / (2.0 * RadiusSq);
    const double lat = core::exact::asin(std::clamp(dir.z, -1.0, 1.0));
    const double cosLat = std::sqrt(std::max(0.0, 1.0 - dir.z * dir.z));
    const double lon = positiveLon(core::exact::atan2(dir.y, dir.x));
    const int south = std::max(0, int(std::ceil((lat - cap + Pi * 0.5) / latitudeStep - 0.5)));
    const int north = std::min(rows - 1, int(std::floor((lat + cap + Pi * 0.5) / latitudeStep - 0.5)));

    struct CellWeight { int row{}, col{}; double weight{}; };
    std::vector<CellWeight> cells;
    cells.reserve(384);
    double areaSum = 0.0;
    // Cell centers are on latitude rings of almost square cells. Normalize with their actual
    // spherical areas so a kernel has the same mass on a pole, at the equator and across longitude zero.
    for (int y = south; y <= north; ++y) {
        const Ring r = ring(y, latitudeStep);
        const double horizontal = r.cosLatitude * cosLat;
        const double vertical = r.sinLatitude * dir.z;
        const double lonSpan = horizontal > 1e-14
            ? core::exact::acos(std::clamp((cosCap - vertical) / horizontal, -1.0, 1.0)) : Pi;
        const int left = int(std::ceil((lon - lonSpan) / r.longitudeStep - 0.5));
        const int right = std::min(left + r.columns - 1, int(std::floor((lon + lonSpan) / r.longitudeStep - 0.5)));
        for (int x = left; x <= right; ++x) {
            const double lonDifference = (double(x) + 0.5) * r.longitudeStep - lon;
            const double cosDistance = horizontal * core::exact::cos(lonDifference) + vertical;
            if (cosDistance < cosCap) continue;
            const double weight = core::exact::exp(-std::max(0.0, 1.0 - cosDistance) * RadiusSq / (sigma * sigma));
            areaSum += weight * r.area;
            cells.push_back({y, (x + r.columns) % r.columns, weight});
        }
    }
    if (cells.empty()) return;
    auto& field = volcanic.fall[level];
    if (!field) field = std::make_shared<weather::VolcanicFallLevel>();
    else if (field.use_count() > 1) field = std::make_shared<weather::VolcanicFallLevel>(*field);
    const double scale = mass / areaSum;
    for (const CellWeight& cell : cells) add(*field, cell.row, cell.col, scale * cell.weight);
    volcanic.fallenKg += mass;
}

double volcanicAshFallAt(const weather::SpectralAir& air, geometry::Vec3 dir) {
    if (!(air.volcanic.fallenKg > 0.0)) return 0.0;
    const double lat = core::exact::asin(std::clamp(dir.z, -1.0, 1.0));
    const double lon = positiveLon(core::exact::atan2(dir.y, dir.x));
    double load = 0.0;
    for (size_t level = 0; level < weather::VolcanicFallLevels; ++level) {
        const auto& field = air.volcanic.fall[level];
        if (!field) continue;
        const int rows = rowsOn(level);
        const double step = Pi / rows;
        const double row = std::clamp((lat + Pi * 0.5) / step - 0.5, 0.0, double(rows - 1));
        const int south = int(row), north = std::min(rows - 1, south + 1);
        const Ring lower = ring(south, step);
        const double a = sampleRing(*field, south, lon, lower);
        if (lat < -0.5 * Pi + 0.5 * step || lat > 0.5 * Pi - 0.5 * step) {
            double pole = 0.0;
            for (int i = 0; i < lower.columns; ++i) pole += at(*field, south, i);
            const double weight = std::clamp(core::exact::cos(lat) / lower.cosLatitude, 0.0, 1.0);
            load += std::lerp(pole / lower.columns, a, weight);
            continue;
        }
        if (south == north || row == south) { load += a; continue; }
        const double b = sampleRing(*field, north, lon, ring(north, step));
        load += std::lerp(a, b, row - south);
    }
    return load;
}

} // namespace derivean::volcanism
