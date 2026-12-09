#pragma once

namespace Rml {
class Element;
class ElementDocument;
}

namespace derivean::application::ui {

[[nodiscard]] bool setElasticShearDrawing(
    Rml::ElementDocument& document, Rml::Element& specimen, double strainRelativeToReference
);

} // namespace derivean::application::ui
