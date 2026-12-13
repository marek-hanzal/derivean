#include "ui/service/DiagnosticHud.hpp"

#include "planet-map-inspector/fn/FormatMapCell.hpp"
#include "planet-support-map/fn/PrepareSupportLayer.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-archive/schema/BlockReadError.hpp"

namespace derivean::application::ui {

void DiagnosticHud::publishSupportReadings(const render::world::PlanetSurfaceMap& map, std::size_t cell) {
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    const auto strength = render::world::readMapStrength(map, cell);
    setDocumentElementText(*document_, "probe-shear-limit",
                           strength ? formatCellValue(Mode::ShearStrength, strength->shearStrengthPascals).c_str()
                                    : "No reading");
    setDocumentElementText(
        *document_, "probe-shear-strength",
        strength ? formatCellValue(Mode::ShearStrength, strength->retainedShearStrengthPascals).c_str() : "No reading");

    // A paused one-block checkpoint must not reload the same column every frame or on a slice change.
    const bool fromLayer = !map.shellThickness.values.empty();
    if (map.inventory && map.hydrostaticProfile && displayedShellInventory_.lock() == map.inventory &&
        displayedShellProfile_.lock() == map.hydrostaticProfile && displayedShellCell_ == cell &&
        displayedShellFromLayer_ == fromLayer) {
        return;
    }
    try {
        const auto thickness = render::world::readShellThicknessMeters(map, cell);
        setDocumentElementText(*document_, "probe-shell-thickness",
                               thickness ? formatCellValue(Mode::ShellThickness, *thickness).c_str() : "No reading");
        displayedShellInventory_ = map.inventory;
        displayedShellProfile_ = map.hydrostaticProfile;
        displayedShellCell_ = cell;
        displayedShellFromLayer_ = fromLayer;
    } catch (const world::BlockReadError&) {
        displayedShellInventory_.reset();
        setDocumentElementText(*document_, "probe-shell-thickness", "Read failed");
    }
}

} // namespace derivean::application::ui
