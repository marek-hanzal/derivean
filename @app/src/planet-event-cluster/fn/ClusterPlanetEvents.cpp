#include "planet-event-cluster/fn/ClusterPlanetEvents.hpp"

#include "globe/fn/ProjectOrbitalMapPoint.hpp"

#include <glm/geometric.hpp>
#include <numeric>

namespace derivean::application {

std::vector<PlanetEventCluster> clusterPlanetEvents(std::span<const engine::planetEvent::PlanetEvent* const> events,
                                                    const engine::camera::CameraState& camera, float aspectRatio,
                                                    glm::vec2 viewportSize, float clusterDistance) {
    std::vector<PlanetEventCluster> clusters;
    std::vector<glm::vec2> positions;
    std::vector<const engine::planetEvent::PlanetEvent*> visible;
    for (const auto* event : events) {
        if (const auto screenPoint =
                engine::globe::projectOrbitalMapPoint(camera, aspectRatio, event->surfaceDirection)) {
            positions.push_back(*screenPoint * viewportSize);
            visible.push_back(event);
        }
    }

    // Merge connected sets of pins in screen space, including chains of nearby pins.
    std::vector<std::size_t> roots(visible.size());
    std::iota(roots.begin(), roots.end(), 0U);
    const auto rootOf = [&](std::size_t item) {
        while (item != roots[item]) {
            item = roots[item];
        }
        return item;
    };
    for (std::size_t first = 0; first < positions.size(); ++first) {
        for (std::size_t second = first + 1; second < positions.size(); ++second) {
            const auto displacement = positions[first] - positions[second];
            if (glm::dot(displacement, displacement) <= clusterDistance * clusterDistance) {
                roots[rootOf(second)] = rootOf(first);
            }
        }
    }

    std::vector<std::size_t> clusterIndex(visible.size(), visible.size());
    for (std::size_t index = 0; index < visible.size(); ++index) {
        const auto root = rootOf(index);
        if (clusterIndex[root] == visible.size()) {
            clusterIndex[root] = clusters.size();
            clusters.push_back({{}, {}});
        }
        auto& cluster = clusters[clusterIndex[root]];
        cluster.position += positions[index];
        cluster.events.push_back(visible[index]);
    }
    for (auto& cluster : clusters) {
        cluster.position /= static_cast<float>(cluster.events.size());
    }
    return clusters;
}

} // namespace derivean::application
