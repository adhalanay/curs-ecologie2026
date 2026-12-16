### A Pluto.jl notebook ###
# v1.0.4

#> [frontmatter]
#> title = "Cursul XII"
#> description = "Variabile aleatoare discrete și continue"
#> 
#>     [[frontmatter.author]]
#>     name = "Andrei Halanay"

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 7410fe2a-eab7-43a8-b94a-463d42f913f5
begin
	using Pkg
	Pkg.activate(".")
	using Makie, CairoMakie
	using PlutoUI
	using PlutoTeachingTools
	using Statistics, StatsBase, Distributions
	using Random
	using Printf

	# PNG, nu WGLMakie: WGLMakie nu funcționează prin JupyterHub
	CairoMakie.activate!(type = "png", px_per_unit = 2)
	set_theme!(theme_minimal())
	TableOfContents()
end

# ╔═╡ 8fc3426a-a037-47f6-9581-eac9ae1e3b2b
WidthOverDocs()

# ╔═╡ 899ced26-4f8d-4947-b707-bbee340025c9
md"""
# 🎲 Cursul 12 — Variabile aleatoare discrete și continue
"""

# ╔═╡ 8f91de87-6501-4f50-8323-7e855eec44d8
md"""
## 🎯 Obiectivele lecției
1. Să definim precis **variabilele aleatoare** discrete (prin **funcția de probabilitate**) și continue (prin **densitate** și **funcția de repartiție**) și să le calculăm **media** și **varianța**.
2. Să folosim distribuția **geometrică** (cît așteptăm pînă la primul succes) și distribuția **Poisson** (evenimente rare); să comparăm date de teren cu modelul Poisson și să recunoaștem **agregarea**.
3. Să descriem **timpii de așteptare** prin distribuțiile **exponențială** și **Erlang** și să le legăm de procesul Poisson.
4. Să descriem durata de viață prin **funcția de supraviețuire** și **rata de mortalitate**; să interpretăm distribuția **Weibull** și curbele de supraviețuire de tip I, II și III.
"""

# ╔═╡ 149839a9-ea59-4424-8808-268382dd97b2
md"""
## 🔁 0. Ce știm deja
* **Cursul 11:** distribuția **binomială** ``\mathrm{Bin}(n, p)`` numără succesele din ``n`` încercări independente, cu media ``n\,p`` și varianța ``n\,p\,(1 - p)``; distribuția **normală** descrie măsurători, iar probabilitățile sînt **arii** sub o densitate. Probabilitatea este limita frecvențelor relative (simularea lui Mendel).
* **Cursul 11:** pe cele ``20`` de libelule, varianța numărului de paraziți (``\approx 420``) era de ``15`` ori mai mare decît media (``27.45``). Azi aflăm de ce acest raport este important.
* **Cursul 3:** integrala ``\int_a^b f(x)\,dx`` este aria de sub grafic, iar dacă ``F(x) = \int_a^x f(t)\,dt``, atunci ``F' = f``. Ecuația ``N' = -\lambda N`` are soluția ``N(t) = N_0\,e^{-\lambda t}`` (descompunerea exponențială), cu timpul de înjumătățire ``\ln 2/\lambda``.
* **Cursurile 5 și 7:** în modelele structurate pe stadii, o fracțiune ``s`` dintre adulți **supraviețuiește** de la un an la altul. Pentru un individ, ``s`` este o **probabilitate**: cît trăiește, în medie, un adult?

**Două întrebări pentru azi:**
1. 🦟 Sînt paraziții (sau plantele dintr-o pajiște) distribuiți la întîmplare? Ce model ar descrie o distribuție complet aleatoare?
2. ⏳ Cît așteptăm pînă la următorul eveniment (o vizită a unui polenizator, o mutație, moartea unui individ)? Cum depinde riscul de deces de vîrstă?
"""

# ╔═╡ 2f87e423-c926-4f6f-8adf-83dccd15a147
md"""
## 🎲 1. Variabile aleatoare
### 1.1. Definiție
De cele mai multe ori nu ne interesează rezultatul exact al unui experiment aleator, ci un **număr** asociat lui: nu ordinea în care s-au născut puii, ci cîți sînt bolnavi; nu poziția fiecărei plante, ci cîte plante sînt într-un pătrat de ``1`` m².

O **variabilă aleatoare** este o funcție care asociază un număr real fiecărui rezultat din spațiul de selecție ``\Omega``:
```math
X : \Omega \to \mathbb{R} .
```
* ``X`` este **discretă** dacă ia o mulțime finită sau numărabilă de valori ``x_1, x_2, \dots`` (rezultatul unei **numărări**): numărul de ouă dintr-un cuib, numărul de paraziți de pe o gazdă.
* ``X`` este **continuă** dacă poate lua orice valoare dintr-un interval (rezultatul unei **măsurări**): masa unui pui, durata de viață a unui individ, timpul pînă la o vizită a unui polenizator.

*Exemplu.* Încrucișarea ``Aa \times Aa`` are doi descendenți, iar ``X`` este numărul descendenților ``aa``. Fiecare descendent este ``aa`` cu probabilitatea ``\frac14``, independent de celălalt, deci ``X`` ia valorile ``0, 1, 2`` cu probabilitățile
```math
P(X = 0) = \left(\tfrac34\right)^2 = \tfrac{9}{16}, \qquad P(X = 1) = 2 \cdot \tfrac14 \cdot \tfrac34 = \tfrac{6}{16}, \qquad P(X = 2) = \left(\tfrac14\right)^2 = \tfrac{1}{16} .
```
Este distribuția ``\mathrm{Bin}(2, \frac14)`` din Cursul 11.

### 1.2. Variabile aleatoare discrete
O variabilă discretă este descrisă de **funcția de probabilitate** (*probability mass function*) ``p(x_i) = P(X = x_i)``, cu
```math
p(x_i) \ge 0, \qquad \sum_i p(x_i) = 1 .
```
**Media** (valoarea așteptată, speranța matematică) este media valorilor ponderată cu probabilitățile; **varianța** este media pătratului abaterii față de medie:
```math
\mu = E[X] = \sum_i x_i\,p(x_i), \qquad \sigma^2 = \mathrm{Var}[X] = E\left[(X - \mu)^2\right] = \sum_i (x_i - \mu)^2\,p(x_i) .
```
Dezvoltînd pătratul obținem formula, mai comodă în calcule,
```math
\mathrm{Var}[X] = E[X^2] - \left(E[X]\right)^2 = \sum_i x_i^2\,p(x_i) - \mu^2 .
```
**Deviația standard** ``\sigma = \sqrt{\mathrm{Var}[X]}`` se măsoară în aceleași unități ca ``X``. Media este „centrul de greutate” al distribuției: dacă așezăm masele ``p(x_i)`` în punctele ``x_i`` ale unei rigle, rigla stă în echilibru în ``\mu``. Interpretarea frecvențială: media multor observații independente ale lui ``X`` se apropie de ``\mu`` (Cursul 13).

Pentru numere ``a, b``:
```math
E[aX + b] = a\,E[X] + b, \qquad \mathrm{Var}[aX + b] = a^2\,\mathrm{Var}[X] .
```
O translație nu schimbă împrăștierea; schimbarea unității de măsură (de exemplu din grame în kilograme) înmulțește deviația standard cu același factor.

*Exemplu (continuare).* ``E[X] = 0 \cdot \frac{9}{16} + 1 \cdot \frac{6}{16} + 2 \cdot \frac{1}{16} = \frac12``, ``E[X^2] = \frac{6}{16} + \frac{4}{16} = \frac58``, deci ``\mathrm{Var}[X] = \frac58 - \frac14 = \frac38``. Regăsim formulele ``n\,p = 2 \cdot \frac14`` și ``n\,p\,(1 - p) = 2 \cdot \frac14 \cdot \frac34`` din Cursul 11.

### ✅ Verificare rapidă
Numărul de ouă dintr-un cuib al unei specii de păsări este ``2``, ``3`` sau ``4``, cu probabilitățile ``0.2``, ``0.5`` și ``0.3``. Calculați media, varianța și deviația standard.
"""

# ╔═╡ 8d557418-58fd-45eb-b2d7-bc3330657297
hint(md"``E[X] = 2 \cdot 0.2 + 3 \cdot 0.5 + 4 \cdot 0.3 = 3.1``. ``E[X^2] = 4 \cdot 0.2 + 9 \cdot 0.5 + 16 \cdot 0.3 = 10.1``, deci ``\mathrm{Var}[X] = 10.1 - 3.1^2 = 0.49`` și ``\sigma = 0.7``. Media ``3.1`` nu este o valoare posibilă a lui ``X``: niciun cuib nu are ``3.1`` ouă, dar ``100`` de cuiburi au în jur de ``310``.")

# ╔═╡ 7930e744-3f72-4558-9454-517f36b0273c
md"""
### 1.3. Variabile aleatoare continue
Pentru o variabilă continuă probabilitatea unei valori **exacte** este ``0`` (nicio pasăre nu cîntărește exact ``20.000\ldots`` g), deci o descriem prin probabilitățile **intervalelor**. Ca în Cursul 11, acestea sînt arii sub graficul unei **densități de probabilitate** (*probability density function*) ``f``:
```math
P(a \le X \le b) = \int_a^b f(x)\,dx, \qquad f(x) \ge 0, \qquad \int_{-\infty}^{\infty} f(x)\,dx = 1 .
```
Pentru ``\Delta x`` mic, ``P(x \le X \le x + \Delta x) \approx f(x)\,\Delta x``: densitatea este probabilitate **pe unitatea de lungime**, deci poate fi mai mare decît ``1``.

**Funcția de repartiție** (*cumulative distribution function*) este probabilitatea ca ``X`` să nu depășească ``x``:
```math
F(x) = P(X \le x) = \int_{-\infty}^{x} f(t)\,dt .
```
Ea crește de la ``0`` (la ``-\infty``) la ``1`` (la ``+\infty``), ``P(a < X \le b) = F(b) - F(a)`` și, după teorema fundamentală din Cursul 3, ``F'(x) = f(x)``. Funcția de repartiție are sens și pentru variabile discrete; acolo graficul ei este o „scară”, cu un salt de înălțime ``p(x_i)`` în fiecare ``x_i``.

**Media și varianța** se definesc ca în cazul discret, cu integrale în loc de sume:
```math
\mu = E[X] = \int_{-\infty}^{\infty} x\,f(x)\,dx, \qquad \sigma^2 = \mathrm{Var}[X] = \int_{-\infty}^{\infty} (x - \mu)^2\,f(x)\,dx = \int_{-\infty}^{\infty} x^2\,f(x)\,dx - \mu^2 .
```

*Exemplu (distribuția uniformă).* Pe un transect de lungime ``L``, o sămînță cade într-un punct ``X`` ales la întîmplare: ``f(x) = \frac1L`` pentru ``0 \le x \le L`` și ``0`` în rest. Atunci ``F(x) = \frac{x}{L}`` pe ``[0, L]``,
```math
E[X] = \int_0^L \frac{x}{L}\,dx = \frac{L}{2}, \qquad E[X^2] = \int_0^L \frac{x^2}{L}\,dx = \frac{L^2}{3}, \qquad \mathrm{Var}[X] = \frac{L^2}{3} - \frac{L^2}{4} = \frac{L^2}{12} .
```

### 🎛️ Experimentați
În stînga, densitatea ``f`` și aria ``P(X \le x)``; în dreapta, funcția de repartiție ``F`` și tangenta ei în ``x``, a cărei pantă este ``f(x)``.

Distribuția: $(@bind dist_F PlutoUI.Select(["unif" => "uniformă pe [0, 10]", "norm" => "normală N(5, 1.5)", "exp" => "exponențială cu media 2"])) ``\quad x = `` $(@bind x_F PlutoUI.Slider(-0.5:0.1:10.5, show_value=true, default=3.0))
"""

# ╔═╡ 1f89cfe2-4f26-41cc-bb31-dc562b6c0e6f
let
	d = dist_F == "unif" ? Uniform(0, 10) : dist_F == "norm" ? Normal(5, 1.5) : Exponential(2)
	x = x_F
	xs = range(-1, 11, length = 800)
	xi = range(-1, x, length = 400)

	fig = Figure(size = (1050, 420))
	ax1 = Axis(fig[1, 1], title = "Densitatea f",
		subtitle = @sprintf("aria colorată = P(X ≤ %.1f) = %.3f", x, cdf(d, x)),
		xlabel = "x", ylabel = "f(x)", limits = (-1, 11, 0, 1.1 * maximum(pdf.(d, xs))))
	band!(ax1, xi, zero.(xi), pdf.(d, xi), color = (:darkorange, 0.45))
	lines!(ax1, xs, pdf.(d, xs), color = :black, linewidth = 3)

	ax2 = Axis(fig[1, 2], title = "Funcția de repartiție F",
		subtitle = @sprintf("F(%.1f) = %.3f;  panta tangentei = f(%.1f) = %.3f", x, cdf(d, x), x, pdf(d, x)),
		xlabel = "x", ylabel = "F(x)", limits = (-1, 11, -0.03, 1.08))
	hlines!(ax2, [0, 1], color = (:gray50, 0.6), linestyle = :dot)
	lines!(ax2, xs, cdf.(d, xs), color = :royalblue, linewidth = 3)
	t = [x - 1.5, x + 1.5]
	lines!(ax2, t, cdf(d, x) .+ pdf(d, x) .* (t .- x), color = :crimson, linestyle = :dash, linewidth = 2)
	scatter!(ax2, [x], [cdf(d, x)], color = :darkorange, markersize = 14)
	fig
end

# ╔═╡ d8ffb6ed-a74b-42b2-beaa-0c20a445083c
md"""
### 🤔 Ce am observat?
* ``F`` crește repede acolo unde densitatea este mare și este aproape constantă acolo unde densitatea este aproape ``0``: panta lui ``F`` este ``f``.
* Pentru distribuția uniformă, ``F`` este o dreaptă pe ``[0, 10]``; pentru cea normală, ``F`` are forma unui „S”, cu punctul de inflexiune în medie; pentru cea exponențială, ``F(x) = 1 - e^{-x/2}`` crește cel mai repede la ``x = 0``.
* Valoarea ``x`` pentru care ``F(x) = \frac12`` este **mediana**. Pentru distribuția exponențială mediana (``2\ln 2 \approx 1.39``) este mai mică decît media (``2``): coada lungă spre dreapta trage media în sus, ca la paraziții de pe libelule.

### ✅ Verificare rapidă
Pentru distribuția uniformă pe ``[0, 10]``, calculați ``P(2 \le X \le 5)`` și mediana. Verificați cu glisorul.
"""

# ╔═╡ e71a73db-3b81-4184-97a1-567d143ccf17
hint(md"``F(x) = \frac{x}{10}``, deci ``P(2 \le X \le 5) = F(5) - F(2) = 0.5 - 0.2 = 0.3``. Mediana rezolvă ``F(x) = \frac12``: ``x = 5``, aceeași cu media, pentru că densitatea este simetrică.")

# ╔═╡ f3294ae9-93cb-4656-8c8d-3cf6c37ca9d8
md"""
### 1.4. Rezumat: discret și continuu

| Concept | Variabilă discretă (numărare) | Variabilă continuă (măsurare) |
| :--- | :--- | :--- |
| **Descriere** | funcția de probabilitate ``p(x_i) = P(X = x_i)`` | densitatea ``f(x)``; ``P(X = x) = 0`` |
| **Normare** | ``\sum_i p(x_i) = 1`` | ``\int_{-\infty}^{\infty} f(x)\,dx = 1`` |
| **Probabilitatea unui interval** | ``\sum_{a \le x_i \le b} p(x_i)`` | ``\int_a^b f(x)\,dx`` |
| **Funcția de repartiție** ``F(x) = P(X \le x)`` | ``\sum_{x_i \le x} p(x_i)`` (o scară) | ``\int_{-\infty}^x f(t)\,dt``, cu ``F' = f`` |
| **Media** ``\mu`` | ``\sum_i x_i\,p(x_i)`` | ``\int x\,f(x)\,dx`` |
| **Varianța** ``\sigma^2`` | ``\sum_i (x_i - \mu)^2\,p(x_i)`` | ``\int (x - \mu)^2\,f(x)\,dx`` |
"""

# ╔═╡ a9de577d-b701-49b9-9faa-49a13ef3b6f8
md"""
## 🔢 2. Distribuții discrete: geometrică și Poisson
### 2.1. Distribuția geometrică
Repetăm, independent, un experiment cu probabilitatea de succes ``p`` pînă la primul succes. Fie ``X`` numărul de **eșecuri dinaintea primului succes**. Evenimentul ``X = k`` înseamnă ``k`` eșecuri urmate de un succes, deci
```math
P(X = k) = (1 - p)^k\,p, \qquad k = 0, 1, 2, \dots
```
Probabilitățile formează o progresie geometrică (de aici numele), cu suma ``p \cdot \frac{1}{1 - (1 - p)} = 1``. Se poate arăta că
```math
E[X] = \frac{1 - p}{p}, \qquad \mathrm{Var}[X] = \frac{1 - p}{p^2} .
```
Numărul total de încercări, ``X + 1``, are media ``\frac1p``: un eveniment cu probabilitatea ``\frac{1}{10}`` se produce, în medie, o dată la ``10`` încercări.

*Exemple:*
* **Durata de viață.** Un adult supraviețuiește fiecărui an cu probabilitatea ``s``, independent de vîrstă (ca în modelele din Cursurile 5 și 7). Numărul de ani pe care îi mai trăiește este geometric, cu „succesul” moartea, ``p = 1 - s``: în medie ``\frac{s}{1 - s}`` ani. Pentru ``s = 0.8``, în medie ``4`` ani.
* **Vînătoarea.** Un prădător reușește un atac cu probabilitatea ``p = 0.25``: numărul de atacuri eșuate înainte de prima captură are media ``3``.
* **Mutații.** Numărul de diviziuni celulare pînă la apariția unei mutații de rezistență la un antibiotic, dacă fiecare diviziune produce mutația cu probabilitatea ``p``.

**Lipsa memoriei.** Deoarece ``P(X \ge k) = (1 - p)^k`` (primele ``k`` încercări sînt eșecuri),
```math
P(X \ge m + k \mid X \ge m) = \frac{(1 - p)^{m + k}}{(1 - p)^m} = (1 - p)^k = P(X \ge k) .
```
Un adult care a trăit deja ``m`` ani are în față aceeași durată de viață medie ca unul tînăr: modelul nu descrie **îmbătrînirea**. Vom reveni la această observație în secțiunea 3.

### 🎛️ Experimentați
Probabilitatea de succes ``p``: $(@bind p_geo PlutoUI.Slider(0.05:0.05:0.95, show_value=true, default=0.2))
"""

# ╔═╡ fc4e8ad6-25f2-42f0-8815-6b345043b7c1
let
	d = Geometric(p_geo)
	kmax = min(60, ceil(Int, quantile(d, 0.995)))
	k = 0:kmax

	fig = Figure(size = (950, 430))
	ax = Axis(fig[1, 1], title = "Distribuția geometrică (p = $p_geo)",
		subtitle = @sprintf("media (1 − p)/p = %.2f,  deviația standard √(1 − p)/p = %.2f,  P(X ≥ 10) = (1 − p)¹⁰ = %.3f",
			mean(d), std(d), ccdf(d, 9)),
		xlabel = "Numărul de eșecuri dinaintea primului succes (k)", ylabel = "P(X = k)",
		limits = (-1, kmax + 1, 0, nothing))
	barplot!(ax, k, pdf.(d, k), color = (:teal, 0.6), strokecolor = :black, strokewidth = 1)
	vlines!(ax, mean(d), color = :crimson, linestyle = :dash, linewidth = 2, label = "media")
	axislegend(ax, position = :rt)
	fig
end

# ╔═╡ a5580c8a-23ae-4af1-b3f5-a56456ef4e8b
md"""
### 🤔 Ce am observat?
* Fiecare bară este de ``1 - p`` ori mai mică decît precedenta, deci valoarea cea mai probabilă este **întotdeauna** ``k = 0``, oricît de mică ar fi ``p``.
* Cînd ``p`` scade, coada se lungește, iar media ``\frac{1 - p}{p}`` și deviația standard cresc foarte repede: pentru evenimente rare, timpul de așteptare este lung **și** foarte variabil.
* Deviația standard este puțin mai mare decît media: durata de viață a doi adulți din aceeași populație poate fi foarte diferită.

### ✅ Verificare rapidă
Un adult supraviețuiește fiecărui an cu probabilitatea ``0.9``. Cîți ani mai trăiește, în medie? Care este probabilitatea să mai trăiască cel puțin ``10`` ani? Dacă a ajuns la ``20`` de ani, care este probabilitatea să mai trăiască încă ``10``?
"""

# ╔═╡ 7e6971c0-e94c-4e04-ac30-9e03372a2166
hint(md"Media este ``\frac{s}{1 - s} = \frac{0.9}{0.1} = 9`` ani. ``P(X \ge 10) = 0.9^{10} \approx 0.35``. Prin lipsa memoriei, răspunsul la ultima întrebare este tot ``0.35``. La animalele reale, supraviețuirea depinde de vîrstă; de aceea modelele din Cursurile 5 și 7 împart populația pe stadii.")

# ╔═╡ 9778f2b4-e240-4776-9f1b-067f10523062
md"""
### 2.2. Distribuția Poisson: evenimente rare
Împărțim un interval de timp (sau o suprafață, sau o secvență de ADN) în ``n`` bucăți mici. În fiecare bucată se produce un eveniment cu probabilitatea ``\frac{\lambda}{n}``, independent de celelalte bucăți. Numărul de evenimente este ``\mathrm{Bin}(n, \frac{\lambda}{n})``, cu media ``\lambda``. Cînd ``n \to \infty``,
```math
\binom{n}{k}\left(\frac{\lambda}{n}\right)^k\left(1 - \frac{\lambda}{n}\right)^{n - k} = \frac{\lambda^k}{k!}\cdot\underbrace{\frac{n(n - 1)\cdots(n - k + 1)}{n^k}}_{\to\, 1}\cdot\underbrace{\left(1 - \frac{\lambda}{n}\right)^{n}}_{\to\, e^{-\lambda}}\cdot\underbrace{\left(1 - \frac{\lambda}{n}\right)^{-k}}_{\to\, 1} \longrightarrow e^{-\lambda}\,\frac{\lambda^k}{k!} .
```
O variabilă ``X`` cu
```math
P(X = k) = e^{-\lambda}\,\frac{\lambda^k}{k!}, \qquad k = 0, 1, 2, \dots
```
are **distribuția Poisson** de parametru ``\lambda > 0``. Ea descrie numărul de evenimente rare și independente dintr-un interval fix, iar
```math
E[X] = \mathrm{Var}[X] = \lambda .
```
Egalitatea dintre medie și varianță este „amprenta” distribuției Poisson.

*Exemple:* numărul de plantule dintr-un pătrat de ``1`` m² (un **cadran**), dacă plantele sînt răspîndite complet la întîmplare; numărul de mutații dintr-o secvență de ADN; numărul de vizite ale polenizatorilor la o floare într-o oră; numărul de colonii de bacterii dintr-un pătrățel al unei plăci Petri.

### 🎛️ Experimentați
Barele sînt distribuția Poisson, iar punctele distribuția binomială ``\mathrm{Bin}(n, \frac{\lambda}{n})``, cu aceeași medie.

Media ``\lambda``: $(@bind λ_pois PlutoUI.Slider(0.5:0.5:10.0, show_value=true, default=3.0)) ``\quad`` Numărul de bucăți ``n``: $(@bind n_pois PlutoUI.Slider([10, 15, 20, 30, 50, 100, 1000], show_value=true, default=15))
"""

# ╔═╡ ebd99cdf-1e90-422e-a6fc-a65d094c4d0f
let
	λ, n = λ_pois, n_pois
	dP, dB = Poisson(λ), Binomial(n, λ / n)
	kmax = ceil(Int, λ + 4sqrt(λ) + 2)
	k = 0:kmax
	dif = maximum(abs.(pdf.(dP, k) .- pdf.(dB, k)))

	fig = Figure(size = (950, 460))
	ax = Axis(fig[1, 1], title = "Poisson(λ = $λ) și Bin($n, λ/$n)",
		subtitle = @sprintf("Poisson: media = varianța = %.1f;  binomiala: media %.1f, varianța %.2f;  diferența maximă dintre probabilități: %.4f",
			λ, mean(dB), var(dB), dif),
		xlabel = "Numărul de evenimente (k)", ylabel = "P(X = k)", limits = (-1, kmax + 1, 0, nothing))
	barplot!(ax, k, pdf.(dP, k), color = (:purple, 0.45), strokecolor = :black, strokewidth = 1,
		label = "Poisson(λ)")
	scatter!(ax, k, pdf.(dB, k), color = :black, markersize = 10, label = "Bin(n, λ/n)")
	vlines!(ax, λ, color = :crimson, linestyle = :dash, linewidth = 2, label = "media λ")
	Legend(fig[2, 1], ax, orientation = :horizontal, framevisible = false)
	fig
end

# ╔═╡ e035ea60-afd7-4fe2-9f4d-e50fd7b84d00
md"""
### 🤔 Ce am observat?
* Pentru ``n`` mic față de ``\lambda`` binomiala este mai strînsă decît distribuția Poisson (varianța ei, ``\lambda(1 - \frac{\lambda}{n})``, este mai mică decît ``\lambda``). Cînd ``n`` crește, punctele ajung pe bare: pentru ``n \ge 100`` diferența nu se mai vede.
* Pentru ``\lambda`` mic distribuția este puternic asimetrică, cu maximul la ``0`` (pentru ``\lambda < 1``); pentru ``\lambda`` mare ea seamănă cu un clopot. Explicația este **teorema limită centrală** (Cursul 13).

### ✅ Verificare rapidă
Plantulele unei specii sînt răspîndite la întîmplare, în medie ``2`` pe cadran. Ce proporție din cadrane sînt goale? Ce proporție au cel puțin ``3`` plantule?
"""

# ╔═╡ ffc63456-193b-4067-8bbd-a961310f695a
hint(md"``P(X = 0) = e^{-2} \approx 0.135``: aproximativ ``13.5\%`` din cadrane sînt goale. ``P(X \le 2) = e^{-2}\left(1 + 2 + \frac{4}{2}\right) = 5e^{-2} \approx 0.677``, deci ``P(X \ge 3) \approx 0.323``.")

# ╔═╡ 135e96d7-0485-4273-be20-93c84bfdebd7
md"""
### 2.3. Distribuții aleatoare, regulate și agregate
Distribuția Poisson este modelul de referință pentru o răspîndire **complet aleatoare**: fiecare individ (plantă, parazit) ajunge într-un loc independent de ceilalți. Comparăm datele cu acest model prin **indicele de dispersie**
```math
D = \frac{s^2}{\overline{x}} ,
```
raportul dintre varianța și media numărătorilor (Cursul 11). Pentru o distribuție Poisson ``D \approx 1``.
* ``D < 1``: distribuție **regulată** (uniformă): indivizii se evită, de exemplu plante care concurează pentru apă în deșert, păsări teritoriale.
* ``D \approx 1``: distribuție **aleatoare**.
* ``D > 1``: distribuție **agregată** (în grupuri): semințele cad lîngă planta-mamă, animalele se adună în jurul resurselor, gazdele diferă prin expunere și rezistență la paraziți.

### 🎛️ Experimentați
O parcelă de ``10 \times 10`` m este împărțită în ``100`` de cadrane de ``1`` m², cu aproximativ ``200`` de plante. În stînga, pozițiile plantelor; în dreapta, cîte cadrane conțin ``0, 1, 2, \dots`` plante, comparate cu distribuția Poisson cu aceeași medie.

Tiparul spațial: $(@bind tipar_spatiu PlutoUI.Select(["aleator" => "aleator", "agregat" => "agregat (în grupuri)", "regulat" => "regulat"])) ``\quad`` $(@bind resim_spatiu PlutoUI.Button("Simulează din nou"))
"""

# ╔═╡ 7345ef80-923f-43e3-a2ba-c56743f68d0d
let
	resim_spatiu
	pts = if tipar_spatiu == "aleator"
		[(10rand(), 10rand()) for _ in 1:200]
	elseif tipar_spatiu == "agregat"
		# 20 de plante-mamă, fiecare cu 10 descendenți în jurul ei
		centre = [(10rand(), 10rand()) for _ in 1:20]
		[mod.(c .+ 0.4 .* (randn(), randn()), 10) for c in centre for _ in 1:10]
	else
		# o rețea de 14 × 14 plante, ușor perturbată
		h = 10 / 14
		[mod.(((i - 0.5) * h + 0.1randn(), (j - 0.5) * h + 0.1randn()), 10) for i in 1:14 for j in 1:14]
	end

	nr = zeros(Int, 10, 10)
	for (a, b) in pts
		nr[min(floor(Int, a), 9) + 1, min(floor(Int, b), 9) + 1] += 1
	end
	c = vec(nr)
	m, v = mean(c), var(c)
	k = 0:max(maximum(c), 7)
	observat = [count(==(j), c) for j in k]

	fig = Figure(size = (1100, 480))
	ax1 = Axis(fig[1, 1], title = "Tiparul spațial: $tipar_spatiu", aspect = DataAspect(),
		limits = (0, 10, 0, 10), xticks = 0:2:10, yticks = 0:2:10)
	vlines!(ax1, 0:10, color = (:gray50, 0.4)); hlines!(ax1, 0:10, color = (:gray50, 0.4))
	scatter!(ax1, first.(pts), last.(pts), color = :seagreen, markersize = 7)

	ax2 = Axis(fig[1, 2], title = "Plante pe cadran (100 de cadrane)",
		subtitle = @sprintf("media = %.2f,  varianța = %.2f,  D = s²/x̄ = %.2f", m, v, v / m),
		xlabel = "Numărul de plante dintr-un cadran", ylabel = "Numărul de cadrane", xticks = k)
	barplot!(ax2, k, observat, color = (:seagreen, 0.6), strokecolor = :black, strokewidth = 1,
		label = "observat")
	scatterlines!(ax2, k, 100 .* pdf.(Poisson(m), k), color = :crimson, markersize = 10,
		label = "Poisson cu aceeași medie")
	axislegend(ax2, position = :rt)
	colsize!(fig.layout, 1, Relative(0.42))
	fig
end

# ╔═╡ 3a7f41c4-3d34-4f00-9458-16837dbb3e9e
md"""
### 🤔 Ce am observat?
* **Aleator:** histograma urmează curba Poisson, iar ``D`` este aproape de ``1`` (variază puțin de la o simulare la alta).
* **Agregat:** multe cadrane goale și cîteva foarte populate; varianța este mult mai mare decît media (``D > 1``). Deși media este aceeași, modelul Poisson subestimează și cadranele goale, și pe cele aglomerate.
* **Regulat:** aproape toate cadranele au ``1``, ``2`` sau ``3`` plante, iar ``D`` este mult sub ``1``.

**Paraziții de pe libelule.** Pentru cele ``20`` de libelule din Cursul 11, ``D \approx 15``. Dacă paraziții ar fi răspîndiți la întîmplare, numărul lor pe o libelulă ar fi aproximativ ``\mathrm{Poisson}(27.45)``:
"""

# ╔═╡ faa9253a-d610-44c2-a35c-756ff423f4d5
let
	parazitii = [5, 0, 0, 54, 5, 12, 27, 24, 36, 5, 56, 43, 15, 42, 12, 62, 36, 34, 58, 23]
	m = mean(parazitii)
	model = Poisson(m)
	(media = m, varianta = round(var(parazitii), digits = 1), D = round(var(parazitii) / m, digits = 1),
		libelule_fara_paraziti = count(==(0), parazitii),
		asteptate_Poisson = 20 * pdf(model, 0),
		libelule_cu_cel_putin_50 = count(>=(50), parazitii),
		asteptate_Poisson_50 = round(20 * ccdf(model, 49), sigdigits = 2))
end

# ╔═╡ 3a45b752-9a15-4904-9dfc-cff281bfdd00
md"""
Modelul Poisson prezice practic **nicio** libelulă fără paraziți (``20\,e^{-27.45} \approx 2 \cdot 10^{-11}``) și aproximativ ``0.001`` libelule cu cel puțin ``50`` de paraziți; observăm ``2`` și, respectiv, ``4``. Paraziții sînt puternic **agregați**: cîteva gazde poartă o mare parte din ei. Pentru astfel de date se folosește distribuția **binomială negativă**, care are un parametru în plus pentru agregare.

### ✅ Verificare rapidă
În ``100`` de cadrane s-au numărat în total ``200`` de plantule, dar ``40`` de cadrane sînt goale. Este răspîndirea compatibilă cu o distribuție aleatoare?
"""

# ╔═╡ 7ac584e2-046b-4222-8de9-71fda7b1ef97
hint(md"Media este ``2`` plantule pe cadran. O distribuție aleatoare ar da aproximativ ``100\,e^{-2} \approx 13.5`` cadrane goale, nu ``40``. Prea multe cadrane goale (cu aceeași medie) înseamnă că plantele sînt adunate în grupuri: distribuția este agregată, iar ``D`` ar ieși mult peste ``1``.")

# ╔═╡ c91e25a2-7bc6-4d50-b6b1-83e5c74f499e
md"""
## ⏳ 3. Distribuții continue: timpi de așteptare și supraviețuire
### 3.1. Distribuția exponențială
Evenimentele (vizitele polenizatorilor la o floare, dezintegrările unui izotop, decesele într-o populație cu mortalitate constantă) se produc la întîmplare, cu **rata** ``\lambda`` evenimente pe unitatea de timp: numărul de evenimente din ``[0, t]`` este ``\mathrm{Poisson}(\lambda t)`` (un **proces Poisson**). Fie ``T`` timpul de așteptare pînă la primul eveniment. ``T > t`` înseamnă că în ``[0, t]`` nu s-a produs niciun eveniment, deci
```math
P(T > t) = P(\text{0 evenimente în } [0, t]) = e^{-\lambda t} .
```
Rezultă funcția de repartiție și, derivînd, densitatea:
```math
F(t) = 1 - e^{-\lambda t}, \qquad f(t) = F'(t) = \lambda\,e^{-\lambda t}, \qquad t \ge 0 .
```
Aceasta este **distribuția exponențială** de rată ``\lambda``. Integrînd prin părți (Cursul 3):
```math
E[T] = \int_0^\infty t\,\lambda e^{-\lambda t}\,dt = \frac{1}{\lambda}, \qquad \mathrm{Var}[T] = \frac{1}{\lambda^2} .
```
Timpul mediu de așteptare este inversul ratei: la ``3`` vizite pe oră, așteptăm în medie ``20`` de minute.

**Legătura cu Cursul 3.** Dacă ``N_0`` indivizi au durate de viață independente, exponențiale de rată ``\lambda``, numărul mediu de supraviețuitori la momentul ``t`` este ``N_0\,P(T > t) = N_0\,e^{-\lambda t}``, soluția ecuației ``N' = -\lambda N``. Timpul de înjumătățire ``\frac{\ln 2}{\lambda}`` este **mediana** lui ``T``, mai mică decît media ``\frac1\lambda``.

**Lipsa memoriei.** Ca la distribuția geometrică (al cărei analog continuu este),
```math
P(T > s + t \mid T > s) = \frac{e^{-\lambda(s + t)}}{e^{-\lambda s}} = e^{-\lambda t} = P(T > t) :
```
un atom nu „îmbătrînește”, iar timpul petrecut așteptînd un polenizator nu scurtează așteptarea care urmează.

### 3.2. Distribuția Erlang: așteptarea celui de-al ``n``-lea eveniment
Fie ``T_n`` timpul pînă la al ``n``-lea eveniment al unui proces Poisson de rată ``\lambda``: suma a ``n`` timpi de așteptare exponențiali independenți. ``T_n > t`` înseamnă mai puțin de ``n`` evenimente în ``[0, t]``:
```math
P(T_n > t) = \sum_{k=0}^{n-1} e^{-\lambda t}\,\frac{(\lambda t)^k}{k!} .
```
Derivînd (Exercițiul 5) obținem densitatea **distribuției Erlang** (un caz particular al distribuției **Gamma**):
```math
f(t) = \frac{\lambda^n\,t^{n-1}}{(n - 1)!}\,e^{-\lambda t}, \qquad t \ge 0, \qquad E[T_n] = \frac{n}{\lambda}, \qquad \mathrm{Var}[T_n] = \frac{n}{\lambda^2} .
```
*Exemple:*
* **Dezvoltarea pe stadii.** O larvă trece prin ``n`` stadii, iar durata fiecăruia este exponențială, cu media ``\frac1\lambda``: timpul total de dezvoltare este Erlang. Acest „truc al lanțului liniar” se folosește pentru a introduce întîrzieri realiste în modelele cu ecuații diferențiale.
* **Cancerogeneza în mai multe etape** (Armitage și Doll, 1954): o celulă devine malignă după ce acumulează ``n`` mutații critice, fiecare apărînd la întîmplare.

### 🎛️ Experimentați
Simulăm ``5000`` de sume a cîte ``n`` timpi de așteptare exponențiali (histograma) și le comparăm cu densitatea Erlang (linia albastră). Linia întreruptă este densitatea exponențială (``n = 1``).

Rata ``\lambda``: $(@bind λ_erl PlutoUI.Slider(0.25:0.25:2.0, show_value=true, default=0.5)) ``\quad`` Numărul de evenimente (stadii) ``n``: $(@bind n_erl PlutoUI.Slider(1:1:20, show_value=true, default=3))
"""

# ╔═╡ 87085272-671a-4652-b5a3-355329639a0c
let
	λ, n = λ_erl, n_erl
	d = Gamma(n, 1 / λ)   # Erlang(n, λ) = Gamma cu forma n și scala 1/λ
	sume = [sum(rand(Exponential(1 / λ), n)) for _ in 1:5000]
	tmax = max(quantile(d, 0.999), quantile(Exponential(1 / λ), 0.99))
	ts = range(0, tmax, length = 500)

	fig = Figure(size = (950, 450))
	ax = Axis(fig[1, 1], title = "Timpul pînă la al $n-lea eveniment (λ = $λ)",
		subtitle = @sprintf("media n/λ = %.2f,  deviația standard √n/λ = %.2f,  deviația standard relativă σ/μ = 1/√n = %.2f",
			mean(d), std(d), 1 / sqrt(n)),
		xlabel = "Timpul t", ylabel = "Densitatea", limits = (0, tmax, 0, nothing))
	hist!(ax, sume, bins = range(0, tmax, length = 60), normalization = :pdf,
		color = (:steelblue, 0.35), strokecolor = (:steelblue, 0.6), strokewidth = 0.5, label = "simulare")
	lines!(ax, ts, pdf.(Exponential(1 / λ), ts), color = :darkorange, linewidth = 2.5, linestyle = :dash,
		label = "exponențiala (n = 1)")
	lines!(ax, ts, pdf.(d, ts), color = :royalblue, linewidth = 3, label = "Erlang (n = $n)")
	vlines!(ax, mean(d), color = :crimson, linestyle = :dash, linewidth = 2, label = "media n/λ")
	axislegend(ax, position = :rt)
	fig
end

# ╔═╡ 16b99086-5e0f-4db4-9b38-9d19bb312b43
md"""
### 🤔 Ce am observat?
* Pentru ``n = 1`` regăsim exponențiala: cele mai scurte așteptări sînt cele mai probabile. Pentru ``n \ge 2`` densitatea pornește din ``0`` și are un maxim în ``t = \frac{n - 1}{\lambda}``: e puțin probabil ca mai multe evenimente să se producă foarte repede.
* Cînd ``n`` crește, distribuția devine tot mai **simetrică**, în formă de clopot: o sumă de multe variabile independente este aproximativ normală (**teorema limită centrală**, Cursul 13).
* Deviația standard **relativă** ``\frac{\sigma}{\mu} = \frac{1}{\sqrt{n}}`` scade: durata totală a unei dezvoltări cu multe stadii este mult mai previzibilă decît durata unui singur stadiu.

### ✅ Verificare rapidă
Un polenizator vizitează o floare, în medie, de ``3`` ori pe oră. Care este timpul mediu de așteptare pînă la prima vizită? Care este probabilitatea ca într-o oră să nu vină niciun polenizator? Am așteptat deja ``20`` de minute; care este probabilitatea să mai așteptăm cel puțin ``20``?
"""

# ╔═╡ 9818b318-a0e3-4dee-abc7-19c62d00c37f
hint(md"``\lambda = 3`` pe oră, deci ``E[T] = \frac13`` oră ``= 20`` de minute. ``P(T > 1) = e^{-3} \approx 0.05``. Prin lipsa memoriei, ``P(T > \frac23 \mid T > \frac13) = P(T > \frac13) = e^{-1} \approx 0.37``: cele ``20`` de minute deja așteptate nu ajută.")

# ╔═╡ 848ac2db-f077-4c55-8e68-5db6bd9381c8
md"""
### 3.3. Supraviețuire și rata de mortalitate; distribuția Weibull
Fie ``T`` durata de viață a unui individ, cu densitatea ``f`` și funcția de repartiție ``F``. **Funcția de supraviețuire** este probabilitatea de a fi încă în viață la vîrsta ``t``:
```math
S(t) = P(T > t) = 1 - F(t) .
```
**Rata de mortalitate** (riscul instantaneu, *hazard rate*) ``h(t)`` măsoară riscul de deces al unui individ care a ajuns la vîrsta ``t``: ``P(t < T \le t + \Delta t \mid T > t) \approx h(t)\,\Delta t``. Deoarece această probabilitate condiționată este ``\frac{F(t + \Delta t) - F(t)}{S(t)}``,
```math
h(t) = \frac{f(t)}{S(t)} = -\frac{S'(t)}{S(t)} .
```
Invers, ``S' = -h(t)\,S`` este o ecuație diferențială liniară (Cursul 3), cu ``S(0) = 1``, deci
```math
S(t) = \exp\left(-\int_0^t h(u)\,du\right) .
```
Pentru distribuția exponențială ``h(t) = \lambda`` este **constantă**: riscul nu depinde de vîrstă (lipsa memoriei). Pentru a descrie îmbătrînirea sau mortalitatea juvenilă ridicată avem nevoie de o rată care variază.

**Distribuția Weibull** de **formă** ``k > 0`` și **scală** ``\theta > 0`` (o durată) are rata de mortalitate de tip putere:
```math
h(t) = \frac{k}{\theta}\left(\frac{t}{\theta}\right)^{k - 1}, \qquad S(t) = e^{-(t/\theta)^k}, \qquad f(t) = h(t)\,S(t) = \frac{k}{\theta}\left(\frac{t}{\theta}\right)^{k - 1} e^{-(t/\theta)^k} .
```
* ``k < 1``: riscul **scade** cu vîrsta; mulți indivizi mor tineri, iar supraviețuitorii trăiesc mult.
* ``k = 1``: riscul este **constant**; regăsim distribuția exponențială cu ``\lambda = \frac1\theta``.
* ``k > 1``: riscul **crește** cu vîrsta (îmbătrînire, uzură).

**Curbele de supraviețuire** (Deevey, 1947) reprezintă ``S(t)`` pe o scară **logaritmică**, pe care ``\ln S(t) = -(t/\theta)^k``:
* **tipul I** (convexă, ``k > 1``): mortalitate mică pînă la bătrînețe: oamenii din țările dezvoltate, mamiferele mari;
* **tipul II** (dreaptă, ``k = 1``): mortalitate constantă: multe păsări mici, unele reptile;
* **tipul III** (concavă, ``k < 1``): mortalitate juvenilă foarte mare: pești, stridii, arbori, insecte, care produc foarte mulți descendenți.

### 🎛️ Experimentați
Linia gri întreruptă este distribuția exponențială (``k = 1``) cu aceeași scală ``\theta``.

Forma ``k``: $(@bind k_wei PlutoUI.Slider(0.3:0.1:4.0, show_value=true, default=0.5)) ``\quad`` Scala ``\theta`` (ani): $(@bind θ_wei PlutoUI.Slider(1.0:0.5:10.0, show_value=true, default=5.0))
"""

# ╔═╡ 02c78762-8189-4fb9-bd80-10ccae2aa8b3
let
	k, θ = k_wei, θ_wei
	d, d1 = Weibull(k, θ), Weibull(1, θ)
	ts = range(0.02, 20, length = 600)
	h(t, k) = (k / θ) * (t / θ)^(k - 1)
	tip = isapprox(k, 1; atol = 0.01) ? "tipul II" : k > 1 ? "tipul I" : "tipul III"

	fig = Figure(size = (1150, 440))
	Label(fig[0, 1:3], @sprintf("Weibull(k = %.1f, θ = %.1f): durata medie de viață θ Γ(1 + 1/k) = %.2f ani, mediana θ (ln 2)^(1/k) = %.2f ani\ncurbă de supraviețuire de %s",
		k, θ, mean(d), median(d), tip), fontsize = 16, font = :bold)

	fmax = 1.15 * maximum(pdf.(d, range(0.3, 20, length = 300)))
	ax1 = Axis(fig[1, 1], title = "Densitatea f(t)", xlabel = "Vîrsta t (ani)",
		limits = (0, 20, 0, max(fmax, 1.15 * pdf(d1, 0.3))))
	lines!(ax1, ts, pdf.(d1, ts), color = :gray50, linestyle = :dash, linewidth = 2)
	lines!(ax1, ts, pdf.(d, ts), color = :crimson, linewidth = 3)

	ax2 = Axis(fig[1, 2], title = "Supraviețuirea S(t), scară logaritmică", xlabel = "Vîrsta t (ani)",
		yscale = log10, limits = (0, 20, 1e-4, 1.5))
	lines!(ax2, ts, max.(ccdf.(d1, ts), 1e-6), color = :gray50, linestyle = :dash, linewidth = 2)
	lines!(ax2, ts, max.(ccdf.(d, ts), 1e-6), color = :royalblue, linewidth = 3)

	hmax = 1.2 * max(maximum(h.(ts[ts .>= 1], k)), 1 / θ)
	ax3 = Axis(fig[1, 3], title = "Rata de mortalitate h(t)", xlabel = "Vîrsta t (ani)",
		limits = (0, 20, 0, hmax))
	lines!(ax3, ts, fill(1 / θ, length(ts)), color = :gray50, linestyle = :dash, linewidth = 2)
	lines!(ax3, ts, h.(ts, k), color = :darkgreen, linewidth = 3)
	fig
end

# ╔═╡ 73b8b415-40fc-47a2-98dc-7897cb00c78b
md"""
### 🤔 Ce am observat?
* Pentru ``k = 1`` cele trei curbe coincid cu cele gri: ``S`` este o dreaptă pe scara logaritmică, iar rata de mortalitate este constantă, ``\frac1\theta``.
* Pentru ``k > 1`` (de exemplu ``k = 3``), ``S(t)`` rămîne aproape de ``1``, apoi scade brusc în jurul lui ``t \approx \theta``: aproape toți indivizii mor la vîrste apropiate (tipul I). Densitatea devine un clopot.
* Pentru ``k < 1`` rata de mortalitate este foarte mare la naștere și scade: ``S`` cade repede la început, iar puținii supraviețuitori trăiesc foarte mult (tipul III). Durata medie de viață este mult mai mare decît mediana.
* Același ``\theta``, dar valori diferite ale lui ``k``, dau populații cu demografii complet diferite. Forma curbei de supraviețuire spune mai mult decît durata medie de viață.

### ✅ Verificare rapidă
Durata de viață a unei specii are distribuția Weibull cu ``k = 2`` și ``\theta = 10`` ani. Ce proporție din indivizi trăiesc peste ``10`` ani? De cîte ori este mai mare riscul de deces la ``10`` ani decît la ``5`` ani?
"""

# ╔═╡ 76cec7ff-e4fe-41b9-ac5c-90e175273b77
hint(md"``S(10) = e^{-(10/10)^2} = e^{-1} \approx 0.37``. Pentru ``k = 2``, ``h(t) = \frac{2t}{\theta^2}`` este proporțională cu vîrsta, deci riscul la ``10`` ani este de ``2`` ori mai mare decît la ``5`` ani.")

# ╔═╡ 9d5d1cf9-61bd-42e0-9002-014efa508cc1
md"""
## 📝 4. Recapitulare și exerciții

### 🧠 Recapitulare
- 🎲 O **variabilă aleatoare** asociază un număr fiecărui rezultat al unui experiment. Una discretă este descrisă de ``p(x_i) = P(X = x_i)``, una continuă de densitatea ``f``; în ambele cazuri ``F(x) = P(X \le x)``, iar pentru variabile continue ``F' = f``.
- 📐 **Media** ``E[X]`` și **varianța** ``\mathrm{Var}[X] = E[X^2] - (E[X])^2`` se calculează cu sume (discret) sau integrale (continuu).
- 🪙 **Geometrica:** eșecuri pînă la primul succes; fără memorie.
- 🦠 **Poisson:** numărul de evenimente rare și independente; media = varianța ``= \lambda``. Indicele de dispersie ``D = s^2/\overline{x}`` deosebește distribuțiile regulate (``D < 1``), aleatoare (``D \approx 1``) și agregate (``D > 1``).
- ⏳ **Exponențiala:** timpul pînă la primul eveniment al unui proces Poisson; fără memorie; rata de mortalitate constantă. **Erlang:** timpul pînă la al ``n``-lea eveniment, suma a ``n`` exponențiale.
- 📉 **Supraviețuirea** ``S(t) = P(T > t)`` și **rata de mortalitate** ``h = f/S``, cu ``S(t) = \exp(-\int_0^t h)``. **Weibull:** ``h(t) \propto t^{k-1}``, care acoperă curbele de supraviețuire de tip I (``k > 1``), II (``k = 1``) și III (``k < 1``).

| Distribuție | Tip | Probabilitate / densitate | Media | Varianța | Exemplu biologic |
| :--- | :--- | :--- | :---: | :---: | :--- |
| **Geometrică** | discretă | ``(1 - p)^k\,p`` | ``\frac{1 - p}{p}`` | ``\frac{1 - p}{p^2}`` | anii trăiți de un adult cu supraviețuirea anuală ``1 - p`` |
| **Poisson** | discretă | ``e^{-\lambda}\frac{\lambda^k}{k!}`` | ``\lambda`` | ``\lambda`` | plante pe cadran, mutații într-o secvență |
| **Exponențială** | continuă | ``\lambda e^{-\lambda t}`` | ``\frac1\lambda`` | ``\frac{1}{\lambda^2}`` | timpul pînă la vizita unui polenizator |
| **Erlang** | continuă | ``\frac{\lambda^n t^{n-1}}{(n - 1)!}e^{-\lambda t}`` | ``\frac{n}{\lambda}`` | ``\frac{n}{\lambda^2}`` | durata dezvoltării prin ``n`` stadii |
| **Weibull** | continuă | ``\frac{k}{\theta}\left(\frac{t}{\theta}\right)^{k-1}e^{-(t/\theta)^k}`` | ``\theta\,\Gamma(1 + \frac1k)`` | | curbele de supraviețuire de tip I, II, III |

- 🔭 În Cursul 13 vom studia **sume și medii** ale multor variabile aleatoare independente: **legea numerelor mari** (de ce frecvențele se apropie de probabilități) și **teorema limită centrală** (de ce binomiala, distribuția Poisson cu ``\lambda`` mare și distribuția Erlang cu ``n`` mare arată ca un clopot).

---
### ✍️ Exerciții
**Exercițiul 1 (media și varianța).** Numărul de pui născuți de o femelă într-un an are distribuția

| ``k`` | ``0`` | ``1`` | ``2`` | ``3`` |
| :--- | :---: | :---: | :---: | :---: |
| ``P(X = k)`` | ``0.3`` | ``0.2`` | ``0.4`` | ``0.1`` |

a) Calculați media, varianța și deviația standard. Verificați cu codul de mai jos.

b) Fiecare pui este femelă cu probabilitatea ``\frac12``. Care este numărul mediu de pui femele?
"""

# ╔═╡ f5ef92a7-39f6-47bf-b050-2ce12c006b85
# EXERCIȚIUL 1: o distribuție discretă dată prin valori și probabilități
let
	d = DiscreteNonParametric([0, 1, 2, 3], [0.3, 0.2, 0.4, 0.1])
	(media = mean(d), varianta = var(d), deviatia_standard = std(d))
end

# ╔═╡ eae1bf25-0002-4af5-90a1-0c845a196c7c
hint(md"a) ``E[X] = 0.2 + 0.8 + 0.3 = 1.3``; ``E[X^2] = 0.2 + 1.6 + 0.9 = 2.7``; ``\mathrm{Var}[X] = 2.7 - 1.69 = 1.01``; ``\sigma \approx 1.005``. b) În medie jumătate din pui sînt femele: ``0.65``. Formal: o femelă cu ``k`` pui are în medie ``\frac{k}{2}`` pui femele, deci ``E[\text{femele}] = \sum_k P(X = k) \cdot \frac{k}{2} = \frac12 E[X]``. Aceasta este fecunditatea ``f`` dintr-un model structurat pe stadii (Cursul 5).")

# ╔═╡ 57885788-9ae9-4959-a71f-ed597c15e8b6
md"""
**Exercițiul 2 (o densitate).** Distanța (în km) la care o pasăre transportă o sămînță are densitatea ``f(x) = c\,x(2 - x)`` pentru ``0 \le x \le 2`` și ``0`` în rest.

a) Determinați constanta ``c``.

b) Calculați funcția de repartiție ``F`` și probabilitatea ca sămînța să ajungă la cel mult ``500`` m.

c) Calculați media și varianța. Verificați cu sumele Riemann (Cursul 3) din codul de mai jos.
"""

# ╔═╡ 8d59fb79-ee3e-42f5-93a8-c003ccd17d45
# EXERCIȚIUL 2: integrale aproximate prin sume Riemann
let
	c = 3 / 4   # înlocuiți cu valoarea găsită
	f(x) = c * x * (2 - x)
	dx = 1e-4
	xs = dx/2:dx:2   # mijloacele subintervalelor
	aria = sum(f.(xs)) * dx
	μ = sum(xs .* f.(xs)) * dx
	(aria = aria, P_sub_05 = sum(f.(xs[xs .<= 0.5])) * dx, media = μ,
		varianta = sum((xs .- μ) .^ 2 .* f.(xs)) * dx)
end

# ╔═╡ 92c4effb-efcf-4b36-89e0-ddb6502517bf
hint(md"a) ``\int_0^2 x(2 - x)\,dx = 4 - \frac83 = \frac43``, deci ``c = \frac34``. b) ``F(x) = \frac34\left(x^2 - \frac{x^3}{3}\right)`` pentru ``0 \le x \le 2``; ``F(0.5) = \frac34\left(\frac14 - \frac{1}{24}\right) = \frac{5}{32} \approx 0.156``. c) Densitatea este simetrică față de ``1``, deci ``E[X] = 1``. ``E[X^2] = \frac34\int_0^2 (2x^3 - x^4)\,dx = \frac34\left(8 - \frac{32}{5}\right) = 1.2``, deci ``\mathrm{Var}[X] = 0.2`` și ``\sigma \approx 0.45`` km.")

# ╔═╡ e659cf7e-34eb-4b43-a02f-22eead0ac714
md"""
**Exercițiul 3 (aleator sau agregat?).** Pentru două specii de plante s-a numărat cîte exemplare sînt în fiecare din ``100`` de cadrane:

| Plante pe cadran | ``0`` | ``1`` | ``2`` | ``3`` | ``4`` | ``5`` | ``6`` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Specia A (cadrane) | ``30`` | ``35`` | ``22`` | ``9`` | ``4`` | ``0`` | ``0`` |
| Specia B (cadrane) | ``55`` | ``14`` | ``10`` | ``7`` | ``6`` | ``5`` | ``3`` |

a) Calculați media și indicele de dispersie ``D`` pentru fiecare specie.

b) Calculați numărul de cadrane așteptat pentru fiecare valoare, dacă plantele ar fi răspîndite la întîmplare. Ce concluzionați?
"""

# ╔═╡ ed36ea5a-c837-4dc2-a7d4-ddd75b50b3f8
# EXERCIȚIUL 3: numărul de cadrane cu k = 0, 1, …, 6 plante
let
	k = 0:6
	cadrane_A = [30, 35, 22, 9, 4, 0, 0]
	cadrane_B = [55, 14, 10, 7, 6, 5, 3]
	function rezumat(cadrane)
		x = vcat([fill(k[i], cadrane[i]) for i in eachindex(k)]...)   # lista celor 100 de numărători
		m = mean(x)
		(media = m, D = round(var(x) / m, digits = 2),
			asteptat_Poisson = round.(100 .* pdf.(Poisson(m), k), digits = 1))
	end
	(A = rezumat(cadrane_A), B = rezumat(cadrane_B))
end

# ╔═╡ 1f4a940e-6c88-4f4d-a641-405848ca8d59
hint(md"a) Specia A: media ``1.22``, ``D \approx 0.99``. Specia B: media ``1.22`` (aceeași!), ``D \approx 2.5``. b) Pentru media ``1.22``, modelul Poisson prezice aproximativ ``29.5, 36, 22, 8.9, 2.7, 0.7, 0.1`` cadrane: specia A se potrivește foarte bine (distribuție aleatoare). Specia B are prea multe cadrane goale (``55`` față de ``29.5``) și prea multe cadrane cu ``5`` sau ``6`` plante: este agregată.")

# ╔═╡ 86549437-51f3-41df-9034-bb2c613a1141
md"""
**Exercițiul 4 (mortalitate constantă).** Adulții unei specii de cerbi au o rată de mortalitate constantă, iar durata medie de viață rămasă a unui adult este de ``5`` ani.

a) Care este rata ``\lambda``? Care este probabilitatea ca un adult să supraviețuiască un an? Comparați cu parametrul ``s`` al modelelor din Cursurile 5 și 7.

b) Care este mediana duratei de viață rămase?

c) Din ``200`` de cerbi marcați cu zgărzi radio, cîți vor fi, în medie, încă în viață după ``3`` ani?
"""

# ╔═╡ 80715309-24e2-4f3b-bafc-025f87184a80
hint(md"a) ``\lambda = \frac15 = 0.2`` pe an; ``S(1) = e^{-0.2} \approx 0.82``: o rată de mortalitate constantă ``\lambda`` corespunde unei supraviețuiri anuale ``s = e^{-\lambda}``. b) ``\frac{\ln 2}{0.2} \approx 3.47`` ani, mai puțin decît media de ``5`` ani. c) ``200\,e^{-0.6} \approx 110`` cerbi.")

# ╔═╡ 1cbe0630-5dcd-4acc-9c49-7bcfdd3e2740
md"""
**Exercițiul 5 (dezvoltarea pe stadii).** O larvă trece prin ``4`` stadii, iar durata fiecăruia este exponențială, cu media de ``2`` zile, independent de celelalte.

a) Calculați media și deviația standard a timpului total de dezvoltare. Comparați cu o dezvoltare într-un singur stadiu exponențial cu media de ``8`` zile.

b) Care este probabilitatea ca dezvoltarea să se încheie în mai puțin de ``5`` zile, în cele două cazuri? Folosiți codul de mai jos.

c) Derivați ``P(T_n > t) = \sum_{k=0}^{n-1} e^{-\lambda t}\frac{(\lambda t)^k}{k!}`` și arătați că se obține densitatea Erlang (suma este telescopică).
"""

# ╔═╡ 952ebad4-135a-41a8-80f1-c635806aac3c
# EXERCIȚIUL 5: Erlang(n, λ) este Gamma(n, 1/λ) în Distributions.jl
let
	n, media_stadiu = 4, 2.0
	erlang = Gamma(n, media_stadiu)
	un_stadiu = Exponential(n * media_stadiu)
	(media = mean(erlang), deviatia_standard = std(erlang),
		P_sub_5_zile_4_stadii = round(cdf(erlang, 5), digits = 3),
		P_sub_5_zile_1_stadiu = round(cdf(un_stadiu, 5), digits = 3))
end

# ╔═╡ 2e15461b-51ea-42ce-8f9c-3a781b3cfe63
hint(md"a) ``\lambda = 0.5`` pe zi; media ``\frac{n}{\lambda} = 8`` zile, deviația standard ``\frac{\sqrt{n}}{\lambda} = 4`` zile. Cu un singur stadiu, media este tot ``8``, dar deviația standard este ``8`` zile. b) Cu ``4`` stadii, ``P(T < 5) \approx 0.24``; cu un stadiu, ``1 - e^{-5/8} \approx 0.46``. c) Derivata termenului ``k`` este ``\lambda e^{-\lambda t}\left(\frac{(\lambda t)^{k-1}}{(k-1)!} - \frac{(\lambda t)^k}{k!}\right)`` (primul termen lipsește pentru ``k = 0``); însumînd, termenii se reduc doi cîte doi și rămîne ``-\lambda e^{-\lambda t}\frac{(\lambda t)^{n-1}}{(n-1)!}``, adică ``-f(t)``.")

# ╔═╡ 36409b80-dc71-4618-88f4-64ad940d32c0
md"""
**Exercițiul 6 (legea lui Gompertz).** La om, rata de mortalitate a adulților crește aproximativ exponențial cu vîrsta: ``h(t) = a\,e^{b t}`` (B. Gompertz, 1825).

a) Arătați că rata de mortalitate se dublează la fiecare ``\frac{\ln 2}{b}`` ani. Pentru oameni, acest interval este de aproximativ ``8`` ani; cît este ``b``?

b) Calculați funcția de supraviețuire ``S(t)`` folosind formula ``S(t) = \exp\left(-\int_0^t h(u)\,du\right)``.

c) Ce tip de curbă de supraviețuire (I, II sau III) dă legea lui Gompertz?
"""

# ╔═╡ 78c74175-04ee-4177-8282-992771dd5d90
hint(md"a) ``h(t + \tau) = 2h(t)`` înseamnă ``e^{b\tau} = 2``, adică ``\tau = \frac{\ln 2}{b}``; pentru ``\tau = 8`` ani, ``b = \frac{\ln 2}{8} \approx 0.087`` pe an. b) ``\int_0^t a\,e^{bu}\,du = \frac{a}{b}\left(e^{bt} - 1\right)``, deci ``S(t) = \exp\left(-\frac{a}{b}\left(e^{bt} - 1\right)\right)``. c) Rata de mortalitate crește cu vîrsta, deci tipul I: ``\ln S(t) = -\frac{a}{b}(e^{bt} - 1)`` scade din ce în ce mai repede.")

# ╔═╡ Cell order:
# ╟─7410fe2a-eab7-43a8-b94a-463d42f913f5
# ╟─8fc3426a-a037-47f6-9581-eac9ae1e3b2b
# ╟─899ced26-4f8d-4947-b707-bbee340025c9
# ╟─8f91de87-6501-4f50-8323-7e855eec44d8
# ╟─149839a9-ea59-4424-8808-268382dd97b2
# ╟─2f87e423-c926-4f6f-8adf-83dccd15a147
# ╟─8d557418-58fd-45eb-b2d7-bc3330657297
# ╟─7930e744-3f72-4558-9454-517f36b0273c
# ╟─1f89cfe2-4f26-41cc-bb31-dc562b6c0e6f
# ╟─d8ffb6ed-a74b-42b2-beaa-0c20a445083c
# ╟─e71a73db-3b81-4184-97a1-567d143ccf17
# ╟─f3294ae9-93cb-4656-8c8d-3cf6c37ca9d8
# ╟─a9de577d-b701-49b9-9faa-49a13ef3b6f8
# ╟─fc4e8ad6-25f2-42f0-8815-6b345043b7c1
# ╟─a5580c8a-23ae-4af1-b3f5-a56456ef4e8b
# ╟─7e6971c0-e94c-4e04-ac30-9e03372a2166
# ╟─9778f2b4-e240-4776-9f1b-067f10523062
# ╟─ebd99cdf-1e90-422e-a6fc-a65d094c4d0f
# ╟─e035ea60-afd7-4fe2-9f4d-e50fd7b84d00
# ╟─ffc63456-193b-4067-8bbd-a961310f695a
# ╟─135e96d7-0485-4273-be20-93c84bfdebd7
# ╟─7345ef80-923f-43e3-a2ba-c56743f68d0d
# ╟─3a7f41c4-3d34-4f00-9458-16837dbb3e9e
# ╠═faa9253a-d610-44c2-a35c-756ff423f4d5
# ╟─3a45b752-9a15-4904-9dfc-cff281bfdd00
# ╟─7ac584e2-046b-4222-8de9-71fda7b1ef97
# ╟─c91e25a2-7bc6-4d50-b6b1-83e5c74f499e
# ╟─87085272-671a-4652-b5a3-355329639a0c
# ╟─16b99086-5e0f-4db4-9b38-9d19bb312b43
# ╟─9818b318-a0e3-4dee-abc7-19c62d00c37f
# ╟─848ac2db-f077-4c55-8e68-5db6bd9381c8
# ╟─02c78762-8189-4fb9-bd80-10ccae2aa8b3
# ╟─73b8b415-40fc-47a2-98dc-7897cb00c78b
# ╟─76cec7ff-e4fe-41b9-ac5c-90e175273b77
# ╟─9d5d1cf9-61bd-42e0-9002-014efa508cc1
# ╠═f5ef92a7-39f6-47bf-b050-2ce12c006b85
# ╟─eae1bf25-0002-4af5-90a1-0c845a196c7c
# ╟─57885788-9ae9-4959-a71f-ed597c15e8b6
# ╠═8d59fb79-ee3e-42f5-93a8-c003ccd17d45
# ╟─92c4effb-efcf-4b36-89e0-ddb6502517bf
# ╟─e659cf7e-34eb-4b43-a02f-22eead0ac714
# ╠═ed36ea5a-c837-4dc2-a7d4-ddd75b50b3f8
# ╟─1f4a940e-6c88-4f4d-a641-405848ca8d59
# ╟─86549437-51f3-41df-9034-bb2c613a1141
# ╟─80715309-24e2-4f3b-bafc-025f87184a80
# ╟─1cbe0630-5dcd-4acc-9c49-7bcfdd3e2740
# ╠═952ebad4-135a-41a8-80f1-c635806aac3c
# ╟─2e15461b-51ea-42ce-8f9c-3a781b3cfe63
# ╟─36409b80-dc71-4618-88f4-64ad940d32c0
# ╟─78c74175-04ee-4177-8282-992771dd5d90
