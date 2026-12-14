R"refinement(
</head>
<body>
<header class="top">
  <div class="frame top-inner">
    <a class="brand" href="#evidence">DeRivean <span>S09e</span></a>
    <nav aria-label="Sekce ukázky">
      <a href="#evidence">Důkaz</a><a href="#cost">Cena</a><a href="#load">Zatížení</a>
    </nav>
  </div>
</header>
<main class="frame">
  <section class="intro" id="evidence" aria-labelledby="page-title">
    <div>
      <h1 id="page-title">Kde fyzika <br>potřebuje detail</h1>
      <p>Pět stejných čtení, tři různá rozhodnutí. Posuň vrchol a sleduj, kde výpočet potřebuje jemnější řez.</p>
    </div>
    <div class="controls">
      <label for="peak-position">Poloha vrcholu <span>m</span></label>
      <select id="peak-position"></select>
      <label for="error-tolerance">Tolerance hustoty <span>kg/m³</span></label>
      <select id="error-tolerance"></select>
    </div>
  </section>
  <div class="legend" aria-label="Legenda grafů">
    <span><i class="legend-observation"></i> Hrubé čtení</span>
    <span><i class="legend-reference"></i> Nezávislý kontrolní výpočet</span>
    <span><i class="legend-approximation"></i> Hustota po úsecích</span>
    <span><i class="legend-detail"></i> Jemnější úseky řezu</span>
  </div>
  <div class="panels" id="case-panels" aria-live="polite"></div>

  <section class="section" id="cost" aria-labelledby="cost-title">
    <div class="section-heading">
      <h2 id="cost-title">Kolik stojí stejná přesnost</h2>
      <p>Průběh hustoty je už ve výchozím stavu. Tabulka ukazuje cenu čtení podél přímky. Pod ní je srovnání dělení hmoty ve 3D.</p>
    </div>
    <div class="table-scroll">
      <table>
        <caption class="visually-hidden">Náklady na lokální a rovnoměrné zpřesnění</caption>
        <thead><tr><th scope="col">Řez hustoty</th><th scope="col">Úseků</th><th scope="col">Dotazů</th>
          <th scope="col">Nejvyšší možná chyba · kg/m³</th><th scope="col">Chyba vůči kontrole · kg/m³</th>
          <th scope="col">Čas · ms</th></tr></thead>
        <tbody id="cost-results"></tbody>
      </table>
    </div>
    <p class="note" id="cost-note"></p>
    <p id="volume-error"></p>
    <div class="retention" id="partition-results"></div>
    <p class="note">Každý vybraný objem se tu rozdělí jednou. Dělení zachovává průběh hustoty a připravuje menší objemy pro další výpočet. Údaje o paměti pokrývají sledovaná data o hmotě.</p>
  </section>

  <section class="section" id="load" aria-labelledby="load-title">
    <div class="section-heading">
      <h2 id="load-title">Nulový součet sil</h2>
      <p>Dvě předepsané síly tlačí proti sobě. V ukázce rozhodují o dělení uložené hmoty. Tím výpočet zatížení končí.</p>
    </div>
    <div class="load-layout">
      <div class="load-diagram" id="load-diagram"></div>
      <div class="load-results" id="load-results"></div>
    </div>
    <div class="retention" id="retention-results"></div>
  </section>
</main>
<footer class="frame footer">DeRivean · Samostatný kontrolní výpočet S09e</footer>

<script type="application/json" id="refinement-data">
)refinement"
