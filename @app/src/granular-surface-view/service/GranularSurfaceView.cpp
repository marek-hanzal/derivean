#include "granular-surface-view/service/GranularSurfaceView.hpp"

#include "granular-surface-view/fn/BuildGranularSurfaceMesh.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/ElementInstancer.h>
#include <RmlUi/Core/Factory.h>
#include <RmlUi/Core/RenderManager.h>

namespace derivean::application::ui {

GranularSurfaceView::GranularSurfaceView(const Rml::String& tag) : Rml::Element(tag) {}

void GranularSurfaceView::setProfile(std::span<const simulation::granularSurfaceLab::AxialCell> cells,
    std::span<const double> bedElevationsMeters, std::span<const double> heightsMeters,
    double spacingMeters, double referenceHeightMeters, double azimuthRadians) {
    cells_.assign(cells.begin(), cells.end());
    bedElevationsMeters_.assign(bedElevationsMeters.begin(), bedElevationsMeters.end());
    heightsMeters_.assign(heightsMeters.begin(), heightsMeters.end());
    spacingMeters_ = spacingMeters;
    referenceHeightMeters_ = referenceHeightMeters;
    azimuthRadians_ = azimuthRadians;
    needsMesh_ = true;
}

void GranularSurfaceView::OnResize() {
    needsMesh_ = true;
}

void GranularSurfaceView::OnRender() {
    if (needsMesh_) {
        auto* renderManager = GetRenderManager();
        if (renderManager == nullptr) {
            return;
        }
        mesh_ = renderManager->MakeGeometry(buildGranularSurfaceMesh(
            cells_, bedElevationsMeters_, heightsMeters_, spacingMeters_, referenceHeightMeters_, azimuthRadians_,
            GetBox().GetSize(Rml::BoxArea::Content)));
        needsMesh_ = false;
    }
    if (mesh_) {
        mesh_.Render(GetAbsoluteOffset(Rml::BoxArea::Content));
    }
}

void registerGranularSurfaceView() {
    static Rml::ElementInstancerGeneric<GranularSurfaceView> instancer;
    Rml::Factory::RegisterElementInstancer("granular-surface-view", &instancer);
}

} // namespace derivean::application::ui
