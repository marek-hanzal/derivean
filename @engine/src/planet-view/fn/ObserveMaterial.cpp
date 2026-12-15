#include "planet-view/fn/ObserveMaterial.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include <algorithm>

namespace derivean::engine::planetView {
std::optional<MaterialObservation> observeMaterial(const Source& source, const Selection& selection,
                                                   const Reading& reading) {
    // A pick in vacuum never had an owner. Even in another run, only a new pick can start tracking.
    const auto& vacancy = selection.vacantOrigin;
    if (!source.runIdentity() || !source.hasCurrentMaterial() || reading.reference.fields != source.matter->fields ||
        (vacancy && vacancy->siteMeters == reading.positionMeters)) {
        return {};
    }
    const auto& fields = *source.matter->fields;
    const auto& origin = selection.materialOrigin;
    const bool following = origin && origin->siteMeters == reading.positionMeters;
    if (!following && !reading.material) {
        return {};
    }
    // S10 preserves slots. S09e replaces only the split parent with a smaller first child and
    // appends the others. See extendPlanetLayers and docs/motion-view.md for the identity limit.
    const auto point = following ? origin->point : reading.material->point;
    if (point >= fields.extents.size()) {
        return {};
    }
    const auto components = world::pointComponents(fields, point);
    if (following && (origin->runIdentity != *source.runIdentity() || origin->revision > fields.revision ||
                      !std::ranges::equal(components, origin->components))) {
        return {};
    }
    const auto& volume = fields.extents[point];
    return MaterialObservation{*source.runIdentity(),
                               fields.revision,
                               reading.positionMeters,
                               point,
                               {components.begin(), components.end()},
                               world::volumeCentroid(volume),
                               world::materialVolumeCubicMeters(volume),
                               source.material[point].temperatureKelvin};
}
} // namespace derivean::engine::planetView
