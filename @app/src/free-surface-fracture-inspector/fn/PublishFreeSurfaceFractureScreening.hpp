#pragma once

namespace Rml {
class ElementDocument;
}

namespace derivean::application {
struct FreeSurfaceFractureScreening;
}

namespace derivean::application::ui {

void publishFreeSurfaceFractureScreening(Rml::ElementDocument& document, const FreeSurfaceFractureScreening& screening);

} // namespace derivean::application::ui
