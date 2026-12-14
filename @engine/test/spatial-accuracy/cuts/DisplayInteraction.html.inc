R"CUTS(<script>
  const element = (identifier) => document.getElementById(identifier);
  const fixture = element('fixture');
  const position = element('position');
  const detail = element('detail');
  const descriptions = {
    inclined: 'Přerušovaná svislice vyznačuje hranici buněk indexu na X = 1 m. Vrstva má ve směru Z tloušťku 0,05 m na obou stranách. Uvnitř tělesa je průřez podél Y stejný.',
    gap: 'Mezi vrstvami je ve směru Z mezera 0,50 m (od Z = 0,25 do 0,75 m). Tmavá plocha uvnitř obdélníku je změřené prázdno. Přerušovaná svislice vyznačuje hranici buněk indexu na X = 0,5 m.',
    sphere: 'Plocha přesného řezu proti kruhu ukazuje odchylku uloženého tvaru v této rovině. Vpravo jsou buňky obarvené podle obsazenosti jejich středů. Přepnutí hustoty mění pouze odhad vpravo.'
  };
  const previous = new Map();
  let cuts = [];
  function display(destination, source) {
    destination.replaceChildren(source.content.cloneNode(true));
  }
  function paint() {
    const cut = cuts[position.valueAsNumber];
    const data = cut.dataset;
    const content = cut.content;
    const sphere = fixture.value === 'sphere';
    previous.set(fixture.value, position.valueAsNumber);
    position.setAttribute('aria-valuetext', data.offset);
    element('offset').value = data.offset;
    element('plane').textContent = data.plane;
    element('snapshot').textContent = data.snapshot;
    const section = content.querySelector('[data-section]');
    const plot = element('section-plot');
    const detailViewBox = section.dataset.detailViewbox;
    detail.disabled = !detailViewBox;
    display(plot, section);
    if (detail.checked && detailViewBox) {
      const image = plot.querySelector('svg');
      image.classList.add('detail');
      image.setAttribute('viewBox', detailViewBox);
      image.setAttribute('aria-label', 'Detail 12 × 4 cm u horního okraje, čísla pod grafem platí pro celý řez');
    }
    element('section-measurements').textContent = data.measurement;
    if (sphere) {
      const density = element('density').querySelector(':checked').value;
      const sample = content.querySelector(`template[data-sample="${density}"]`);
      display(element('sample-plot'), sample);
      element('sample-measurements').textContent = sample.dataset.measurement;
    }
  }
  function selectFixture() {
    const key = fixture.value;
    const sphere = key === 'sphere';
    cuts = [...document.querySelectorAll(`template[data-cut="${key}"]`)];
    position.max = cuts.length - 1;
    position.value = previous.get(key) ?? cuts.findIndex((cut) => cut.hasAttribute('data-initial'));
    element('spacing').textContent = `${cuts.length} přímých řezů po 2,5 cm`;
    element('description').textContent = descriptions[key];
    element('thin-legend').hidden = key !== 'inclined';
    element('reference-legend').hidden = !sphere;
    element('sampling').hidden = !sphere;
    element('detail-control').hidden = !sphere;
    element('charts').classList.toggle('single', !sphere);
    paint();
  }
  fixture.addEventListener('change', selectFixture);
  position.addEventListener('input', paint);
  detail.addEventListener('change', paint);
  element('density').addEventListener('change', paint);
  selectFixture();
</script>
</main>
</body>
</html>
)CUTS"
