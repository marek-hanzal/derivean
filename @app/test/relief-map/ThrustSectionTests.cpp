#include "OffscreenGpuReadbackTarget.hpp"
#include "thrust-section/fn/PublishThrustSection.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {
namespace {

using simulation::planet::ThrustProfile;

// A synthetic, nonuniformly sampled section with a 100 m tip below
// the host surface. Heights above the reference can have either sign.
ThrustProfile sampleSection() {
    ThrustProfile profile{};
    profile.body = {.hostCellIndex = 95, .sourceCellIndex = 10583, .normalForceNewtons = 2.e-8};
    profile.transfer.emplace();
    profile.transfer->massCounts = 1;
    profile.sourceHeightMeters = -7.5;
    profile.hostHeightMeters = 12.5;
    profile.sourcePressurePascals = -5.e-12;
    profile.hostPressurePascals = 2.e-12;
    profile.reachMeters = 1200.;
    profile.massKilograms = 1.25e12;
    profile.sourceMassKilograms = 8.54722e19;
    profile.hostMassKilograms = 7.68432e19;
    for (std::size_t index = 0; index < profile.stations.size(); ++index) {
        const double fraction = static_cast<double>(index * index) / 256.;
        const double top = -8.5 + 96. * fraction * fraction;
        profile.stations[index] = {.distanceMeters = 1200. * fraction,
                                   .topDepthMeters = top,
                                   .bottomDepthMeters = top + 44. * (1. - fraction)};
    }
    return profile;
}

bool checkPixels(const OffscreenGpuReadbackTarget& target, const std::uint8_t* pixels, Rml::Element& plot, bool shallow,
                 bool detail) {
    const auto origin = plot.GetAbsoluteOffset();
    const auto size = plot.GetBox().GetSize();
    if (origin.x < 0.f || origin.y < 0.f || origin.x + size.x > target.widthPixels() ||
        origin.y + size.y > target.heightPixels() || size.x < 280.f || std::abs(size.x - 3.f * size.y) > 1.f) {
        std::fprintf(stderr, "Thrust section at %.1f,%.1f has unexpected size %.1fx%.1f\n", origin.x, origin.y, size.x,
                     size.y);
        return false;
    }
    // Read through the orange body, with blue host rock on either side.
    // Exclude the contact stroke, pixel rounding and linear interpolation
    // error (below 0.4 m for these 16 intervals).
    for (const double fraction : {0.125, 0.375, 0.625, 0.875}) {
        if (detail) {
            // In a 5 m window the top of a 1.8 km thick portion drops by 4 m.
            for (double offset : {-0.3, 0.3}) {
                const double depth = 4. * fraction * fraction + offset;
                if (depth < 0.) {
                    continue;
                }
                const auto color = target.readRgb(pixels, static_cast<unsigned>(origin.x + size.x * fraction),
                                                  static_cast<unsigned>(origin.y + size.y * depth / 5.));
                if (offset > 0. ? color[0] <= color[2] : color[0] >= color[2]) {
                    return false;
                }
            }
            continue;
        }
        const double top = shallow ? 0. : 4. + 96. * fraction * fraction;
        const double bottom = top + 44. * (1. - fraction);
        for (const double depth : {top - 3., (top + bottom) / 2., bottom + 3.}) {
            if (depth < 0.) {
                continue;
            }
            const auto color =
                target.readRgb(pixels, static_cast<unsigned>(origin.x + size.x * fraction),
                               static_cast<unsigned>(origin.y + size.y * depth / (shallow ? 44. : 100.)));
            const bool inside = depth > top && depth < bottom;
            if (inside ? color[0] <= color[2] : color[0] >= color[2]) {
                std::fprintf(stderr, "Thrust at %.1f m, depth %.2f m: color %d/%d/%d, expected %s\n", 1200. * fraction,
                             depth, color[0], color[1], color[2], inside ? "buried rock" : "host");
                return false;
            }
        }
    }
    return true;
}

bool drawSection(const render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& inspector, Rml::Element& plot,
                 unsigned scale, bool shallow, bool detail) {
    OffscreenGpuReadbackTarget target;
    if (!target.initialize(graphicsDevice, 800 * scale, 600 * scale)) {
        return false;
    }
    auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (!commands) {
        return false;
    }
    SDL_GPUColorTargetInfo color{};
    color.texture = target.colorTexture();
    color.load_op = SDL_GPU_LOADOP_CLEAR;
    color.store_op = SDL_GPU_STOREOP_STORE;
    auto* clear = SDL_BeginGPURenderPass(commands, &color, 1, nullptr);
    if (!clear) {
        SDL_CancelGPUCommandBuffer(commands);
        return false;
    }
    SDL_EndGPURenderPass(clear);
    inspector.renderOverlay(commands, target.colorTexture());
    if (!target.recordDownload(commands)) {
        SDL_CancelGPUCommandBuffer(commands);
        inspector.finishFrameSubmission(false);
        return false;
    }
    bool submitted = false;
    const bool ready = target.submitAndWait(commands, nullptr, &submitted);
    inspector.finishFrameSubmission(submitted);
    const auto* pixels = ready ? target.mapPixels() : nullptr;
    if (!pixels) {
        return false;
    }
    const bool verified = checkPixels(target, pixels, plot, shallow, detail);
    target.unmapPixels();
    return verified;
}

} // namespace

bool verifyThrustSection(const render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& inspector,
                         Rml::Context& context, unsigned scale) {
    auto& document = *context.GetDocument(0);
    auto& section = *document.GetElementById("relief-thrust");
    const auto active = sampleSection();
    auto retained = active;
    retained.transfer.reset();
    retained.body.sourceCellIndex = 94;
    retained.massKilograms = 1.e-14;
    const std::array profiles{active, retained};
    ui::publishThrustSection(document, profiles);
    context.Update();
    const auto text = section.GetInnerRML();
    const auto visible = [&](bool shallow, bool detail = false) {
        auto* chart = document.GetElementById("thrust-chart");
        auto* profile = document.GetElementById("relief-profile");
        return section.IsVisible(true) && chart && chart->GetNumChildren() == 1 &&
               section.GetAbsoluteTop() + section.GetClientHeight() <= profile->GetAbsoluteTop() + 1.f &&
               section.GetScrollWidth() <= section.GetClientWidth() + 1.f &&
               drawSection(graphicsDevice, inspector, *chart->GetChild(0), scale, shallow, detail);
    };
    if (!visible(false)) {
        std::fprintf(stderr, "Thrust chart at %ux: %.1f/%.1f, %s\n", scale, section.GetScrollWidth(),
                     section.GetClientWidth(), text.c_str());
        return false;
    }
    for (const auto* expected :
         {"Source 10583", "Host 95", "Active · last interval", "Tip · 1200 m", "Depth 0–100 m", "Vertical ×4",
          "4 m → 100 m", "1.25e+12 kg", "8.88178e-16 kg", "2e-08 N", "8.54722e+19", "7.68432e+19", "-7.5", "+12.5",
          "-5e-12", "+2e-12", "94 → 95 · Retained", "1e-14 kg"}) {
        if (!text.contains(expected)) {
            std::fprintf(stderr, "Missing section reading %s in %s\n", expected, text.c_str());
            return false;
        }
    }
    for (auto& station : retained.stations) {
        const double fraction = station.distanceMeters / retained.reachMeters;
        station.topDepthMeters = -10. + 4. * fraction * fraction;
        station.bottomDepthMeters = station.topDepthMeters + 1800.;
    }
    ui::publishThrustSection(document, std::span(&retained, 1));
    context.Update();
    const auto detail = section.GetInnerRML();
    if (!visible(false, true) || !detail.contains("Below entry 0–5 m") || !detail.contains("Vertical ×80") ||
        !detail.contains("2.5 m → 6.5 m") || !detail.contains("1802.5 m → 1806.5 m")) {
        std::fprintf(stderr, "Missing upper contact detail: %s\n", detail.c_str());
        return false;
    }
    retained.hostHeightMeters = -12.5;
    for (auto& station : retained.stations) {
        station.topDepthMeters = 12.5 + station.distanceMeters * 1.e-12;
        station.bottomDepthMeters = station.topDepthMeters + 44. * (1. - station.distanceMeters / 1200.);
    }
    ui::publishThrustSection(document, std::span(&retained, 1));
    context.Update();
    const auto remaining = section.GetInnerRML();
    if (!visible(true) || !remaining.contains("Retained · no new entry") || !remaining.contains("0 m → 1.2e-09 m") ||
        remaining.contains("Entered last interval") || remaining.contains("Other contacts")) {
        std::fprintf(stderr, "Retained body readings: %s\n", remaining.c_str());
        return false;
    }
    for (auto& station : retained.stations) {
        station.topDepthMeters = station.bottomDepthMeters = 12.5;
    }
    ui::publishThrustSection(document, std::span(&retained, 1));
    context.Update();
    const auto collapsed = section.GetInnerRML();
    return collapsed.contains("below spatial resolution") && collapsed.contains("1e-14 kg") &&
           !collapsed.contains("Vertical") && !collapsed.contains("thrust-plot");
}

} // namespace derivean::application::test
