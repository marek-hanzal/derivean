#include "profile/fn/StepProfile.hpp"

namespace derivean::profile {
namespace {

std::atomic<StepProfile*> ActiveSlot{nullptr};

} // namespace

StepProfile* activeProfile() {
    return ActiveSlot.load(std::memory_order_relaxed);
}

void setActiveProfile(StepProfile* profile) {
    ActiveSlot.store(profile, std::memory_order_relaxed);
}

} // namespace derivean::profile
