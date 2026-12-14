#pragma once
#include <RmlUi/Core/Context.h>

namespace derivean::application::ui {
// Release outside every control. Never dispatch another release from a click callback.
inline void releasePointer(Rml::Context& context) {
    context.ProcessMouseMove(-1, -1, 0);
    context.ProcessMouseButtonUp(0, 0);
    context.ProcessMouseLeave();
}
} // namespace derivean::application::ui
