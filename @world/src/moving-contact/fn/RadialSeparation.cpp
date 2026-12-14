#include "moving-contact/fn/RadialSeparation.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>
#include <map>
#include <numeric>
#include <tuple>
#include <vector>

namespace derivean::world::moving {
namespace {
using Face = std::array<std::size_t, 3>;
using Corner = std::tuple<double, double, double>;

Vector3Double center(std::span<const MaterialVolume> volumes) {
    auto bounds = volumeBounds(volumes.front());
    for (const auto& volume : volumes) {
        for (auto vertex : volume.cornersMeters) {
            for (auto coordinate : coordinateAxes) {
                bounds.lowerMeters.*coordinate = std::min(bounds.lowerMeters.*coordinate, vertex.*coordinate);
                bounds.upperMeters.*coordinate = std::max(bounds.upperMeters.*coordinate, vertex.*coordinate);
            }
        }
    }
    Vector3Double position;
    for (auto coordinate : coordinateAxes) {
        position.*coordinate = std::midpoint(bounds.lowerMeters.*coordinate, bounds.upperMeters.*coordinate);
    }
    return position;
}

int orientation(const MaterialVolume& volume) {
    const auto& corners = volume.cornersMeters;
    return orientationSign({corners[0], corners[1]}, {corners[0], corners[2]}, {corners[0], corners[3]});
}
} // namespace

bool radialSeparation(std::span<const MaterialVolume> start, std::span<const MaterialVolume> end) {
    if (start.empty() || start.size() != end.size()) {
        return false;
    }
    std::map<Corner, std::size_t> indices;
    std::vector<Vector3Double> destinations;
    std::vector<std::pair<Face, std::size_t>> faces;
    faces.reserve(start.size() * 4);
    for (std::size_t point = 0; point < start.size(); ++point) {
        std::array<std::size_t, 4> vertices;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto& position = start[point].cornersMeters[corner];
            const auto [item, inserted] = indices.try_emplace(
                Corner{position.coordinateX, position.coordinateY, position.coordinateZ}, destinations.size());
            vertices[corner] = item->second;
            if (inserted) {
                destinations.push_back(end[point].cornersMeters[corner]);
            } else if (destinations[item->second] != end[point].cornersMeters[corner]) {
                return false;
            }
        }
        for (std::size_t corner = 0; corner < 4; ++corner) {
            Face face{vertices[(corner + 1) % 4], vertices[(corner + 2) % 4], vertices[(corner + 3) % 4]};
            std::ranges::sort(face);
            faces.emplace_back(face, 4 * point + corner);
        }
    }
    // Opposite faces with identical trajectories cancel. All remaining faces must point strictly
    // outwards for this entire interval. See the multiplicity proof in docs/motion-contact.md.
    std::ranges::sort(faces);
    const auto origin = center(start);
    const auto destination = center(end);
    for (std::size_t index = 0; index < faces.size(); ++index) {
        if (index + 1 < faces.size() && faces[index].first == faces[index + 1].first) {
            ++index;
            continue;
        }
        const auto point = faces[index].second / 4;
        const auto corner = faces[index].second % 4;
        auto initial = start[point], final = end[point];
        initial.cornersMeters[corner] = origin;
        final.cornersMeters[corner] = destination;
        if (orientation(initial) != orientation(start[point]) || !preservesOrientation(initial, final)) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::world::moving
