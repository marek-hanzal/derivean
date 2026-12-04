#include "profile/fn/StepProfile.hpp"

namespace derivean::profile {
namespace {

thread_local StepProfile* ActiveSlot{nullptr};

} // namespace

StepProfile* activeProfile() {
    return ActiveSlot;
}

void setActiveProfile(StepProfile* profile) {
    ActiveSlot = profile;
}

} // namespace derivean::profile
