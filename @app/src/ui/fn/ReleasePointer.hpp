#pragma once

#include <RmlUi/Core/Context.h>

namespace derivean::application::ui {

// Release pointer capture outside every control. Never invoke re-entrantly from an RmlUi click callback.
inline void releasePointer(Rml::Context& context) {
    context.ProcessMouseMove(-1, -1, 0);
    context.ProcessMouseButtonUp(0, 0);
    context.ProcessMouseLeave();
}

} // namespace derivean::application::ui
