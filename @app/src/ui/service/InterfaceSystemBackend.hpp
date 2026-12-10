#pragma once

#include <RmlUi/Core/SystemInterface.h>

namespace derivean::application::ui {

class InterfaceSystemBackend final : public Rml::SystemInterface {
  public:
    double GetElapsedTime() override;
    bool LogMessage(Rml::Log::Type messageType, const Rml::String& message) override;
};

} // namespace derivean::application::ui
