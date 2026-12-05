#pragma once

#include "planet/fn/CheckpointCodec.hpp"
#include "planet/fn/CheckpointMemory.hpp"

#include "volcanism/type/VolcanicFlow.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::planet {

inline void writeVolcanicDeposits(BinWriter& w, const std::shared_ptr<const volcanism::VolcanicDepositSnapshot>& snap) {
    w.flag(snap != nullptr);
    if (!snap) return;
    w.pod(snap->revision);
    std::vector<const volcanism::VolcanicDepositRegion*> validRegions;
    validRegions.reserve(snap->regions.size());
    for (const auto& reg : snap->regions) {
        if (reg) validRegions.push_back(reg.get());
    }
    w.pod(uint64_t(validRegions.size()));
    for (const auto* reg : validRegions) {
        w.pod(reg->anchor.up);
        w.pod(reg->anchor.east);
        w.pod(reg->anchor.south);
        w.pod(reg->anchor.radius);
        std::vector<std::pair<uint32_t, const volcanism::VolcanicDepositPage*>> sortedPages;
        sortedPages.reserve(reg->pages.size());
        for (const auto& [key, page] : reg->pages) {
            if (page) sortedPages.emplace_back(key, page.get());
        }
        std::sort(sortedPages.begin(), sortedPages.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        w.pod(uint64_t(sortedPages.size()));
        for (const auto& [key, page] : sortedPages) {
            w.pod(key);
            for (const auto& c : page->cells) {
                w.pod(c.lavaM);
                w.pod(c.pyroclastM);
                w.pod(c.contactSeconds);
                w.pod(c.heatingSeconds);
                w.pod(c.peakContactK);
                w.pod(c.contactBaseM);
                w.pod(c.ambientKelvin);
                w.pod(uint8_t(c.surfaceMaterial));
                w.pod(uint8_t(c.lavaMaterial));
                w.pod(uint8_t(c.pyroclastMaterial));
                w.pod(uint8_t(c.substrateMaterial));
                w.pod(c.lavaSilicaMassFraction);
                w.pod(c.lastLayerSeconds);
                w.pod(c.iceMeltM);
            }
        }
    }
}

inline bool readVolcanicDeposits(BinReader& r, std::shared_ptr<const volcanism::VolcanicDepositSnapshot>& out) {
    out.reset();
    bool hasDeposits = false;
    r.flag(hasDeposits);
    if (!r.ok) return false;
    if (!hasDeposits) return true;

    auto snap = std::make_shared<volcanism::VolcanicDepositSnapshot>();
    r.pod(snap->revision);
    uint64_t regionCount = 0;
    r.pod(regionCount);
    if (!r.ok || regionCount > 65536) return false;
    snap->regions.reserve(size_t(regionCount));
    constexpr uint8_t MaxMat = uint8_t(material::Material::Count);

    for (uint64_t ri = 0; ri < regionCount; ++ri) {
        auto reg = std::make_shared<volcanism::VolcanicDepositRegion>();
        r.pod(reg->anchor.up);
        r.pod(reg->anchor.east);
        r.pod(reg->anchor.south);
        r.pod(reg->anchor.radius);
        uint64_t pageCount = 0;
        r.pod(pageCount);
        if (!r.ok || !isValidUnitVec3(reg->anchor.up) || !isValidUnitVec3(reg->anchor.east)
            || !isValidUnitVec3(reg->anchor.south)
            || !std::isfinite(reg->anchor.radius) || !(reg->anchor.radius > 0.0)
            || pageCount > 16384) {
            return false;
        }
        reg->pages.reserve(size_t(pageCount));
        uint64_t prevKey = 0;
        for (uint64_t pi = 0; pi < pageCount; ++pi) {
            uint32_t key = 0;
            r.pod(key);
            if (!r.ok || (pi > 0 && uint64_t(key) <= prevKey)) return false;
            prevKey = key;
            auto page = std::make_shared<volcanism::VolcanicDepositPage>();
            for (auto& c : page->cells) {
                uint8_t surfMat = 0, lavaMat = 0, pyroMat = 0, subMat = 0;
                r.pod(c.lavaM);
                r.pod(c.pyroclastM);
                r.pod(c.contactSeconds);
                r.pod(c.heatingSeconds);
                r.pod(c.peakContactK);
                r.pod(c.contactBaseM);
                r.pod(c.ambientKelvin);
                r.pod(surfMat);
                r.pod(lavaMat);
                r.pod(pyroMat);
                r.pod(subMat);
                r.pod(c.lavaSilicaMassFraction);
                r.pod(c.lastLayerSeconds);
                r.pod(c.iceMeltM);
                if (!r.ok || surfMat >= MaxMat || lavaMat >= MaxMat || pyroMat >= MaxMat || subMat >= MaxMat
                    || !std::isfinite(c.lavaM) || c.lavaM < 0.0f
                    || !std::isfinite(c.pyroclastM) || c.pyroclastM < 0.0f
                    || !std::isfinite(c.contactSeconds) || c.contactSeconds < 0.0f
                    || !std::isfinite(c.heatingSeconds) || c.heatingSeconds < 0.0f
                    || !std::isfinite(c.peakContactK) || c.peakContactK < 0.0f
                    || !std::isfinite(c.contactBaseM)
                    || !std::isfinite(c.ambientKelvin) || c.ambientKelvin < 0.0f
                    || !std::isfinite(c.lavaSilicaMassFraction) || c.lavaSilicaMassFraction < 0.0f
                    || c.lavaSilicaMassFraction > 1.0f
                    || !std::isfinite(c.lastLayerSeconds)
                    || !std::isfinite(c.iceMeltM) || c.iceMeltM < 0.0f) {
                    return false;
                }
                c.surfaceMaterial = material::Material(surfMat);
                c.lavaMaterial = material::Material(lavaMat);
                c.pyroclastMaterial = material::Material(pyroMat);
                c.substrateMaterial = material::Material(subMat);
            }
            reg->pages.emplace(key, std::move(page));
        }
        snap->regions.push_back(std::move(reg));
    }
    out = std::move(snap);
    return r.ok;
}

} // namespace derivean::planet
