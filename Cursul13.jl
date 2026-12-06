### A Pluto.jl notebook ###
# v1.0.4

#> [frontmatter]
#> title = "Cursul XIII"
#> description = "Legea numerelor mari și teorema limită centrală"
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

# ╔═╡ dd3b2f7f-6d70-41a7-b151-933a193ba411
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

# ╔═╡ 5ffbbe40-d20b-4aa9-8f86-86a3849a5f94
WidthOverDocs()

# ╔═╡ 1848b500-68ba-4be3-b2b0-2f39be3568d5
begin
	# numărul de paraziți pe 20 de libelule (Cursul 11, secțiunea 1.3)
	parazitii = [5, 0, 0, 54, 5, 12, 27, 24, 36, 5, 56, 43, 15, 42, 12, 62, 36, 34, 58, 23]

	# distribuția empirică: fiecare din cele 20 de valori cu probabilitatea 1/20
	function empirica(x)
		v = sort(unique(x))
		DiscreteNonParametric(v, [count(==(a), x) for a in v] ./ length(x))
	end
	nothing
end

# ╔═╡ 3e7050ab-f070-4495-934b-6de3ec71d7ee
md"""
# 🔔 Cursul 13 — Legea numerelor mari și teorema limită centrală
"""

# ╔═╡ e2b35daa-58bf-4849-b404-92eb0efbdcba
md"""
## 🎯 Obiectivele lecției
1. Să calculăm media și varianța unei **sume** și a **mediei de selecție** pentru variabile aleatoare independente; **eroarea standard** ``\sigma/\sqrt{n}``.
2. Să enunțăm **inegalitatea lui Cebîșev** și **legea numerelor mari** și să înțelegem de ce frecvențele relative se apropie de probabilități.
3. Să enunțăm **teorema limită centrală** și să explicăm de ce distribuția normală apare atît de des în biologie.
4. Să aproximăm distribuțiile **binomială** și **Poisson** prin distribuția normală.
5. Să construim și să interpretăm **intervale de încredere** pentru o medie și pentru o proporție și să alegem mărimea unui eșantion.
"""

# ╔═╡ acd54729-0972-4cec-81fc-9f3ad0e5db9b
md"""
## 🔁 0. Ce știm deja
* **Cursul 11:** în simularea lui Mendel, frecvența relativă a genotipului ``aa`` se stabilizează în jurul lui ``0.25``, iar abaterile scad aproximativ ca ``1/\sqrt{n}``. Pentru ``n`` mare, barele binomialei iau forma unui **clopot**. Distribuția normală ``\mathcal{N}(\mu, \sigma)`` și regula ``68``–``95``–``99.7``.
* **Cursul 12:** media ``E[X]`` și varianța ``\mathrm{Var}[X]`` ale unei variabile aleatoare; distribuția Poisson (media = varianța = ``\lambda``), exponențiala (media ``1/\lambda``, varianța ``1/\lambda^2``). Distribuția Erlang, suma a ``n`` exponențiale independente, devine tot mai simetrică cînd ``n`` crește, iar deviația ei standard relativă este ``1/\sqrt{n}``.
* **Cursul 12:** numărul de paraziți de pe o libelulă are o distribuție foarte împrăștiată și neregulată (``D \approx 15``: multe libelule cu puțini paraziți, un grup cu peste ``50``), departe de orice clopot.

**Două întrebări pentru azi:**
1. 📏 Cîte observații ne trebuie pentru a estima o medie sau o proporție cu o precizie dată? De ce un studiu pe ``429`` de pacienți este mai credibil decît unul pe ``30``?
2. 🔔 De ce atît de multe mărimi biologice (înălțimea, masa la naștere, erorile de măsurare) au o distribuție aproximativ normală, chiar dacă efectele din care provin nu sînt normale?
"""

# ╔═╡ 756d0bb1-d2c4-4be7-abf1-bd116a9bf4eb
md"""
## ➕ 1. Sume de variabile aleatoare independente
Variabilele aleatoare ``X`` și ``Y`` sînt **independente** dacă evenimentele care depind doar de ``X`` sînt independente (Cursul 11) de cele care depind doar de ``Y``: ``P(X \in A,\ Y \in B) = P(X \in A)\,P(Y \in B)``. De exemplu, numerele de pui a două femele din populații diferite, sau doi descendenți diferiți ai aceleiași încrucișări.

**Media și varianța unei sume.**
```math
E[X + Y] = E[X] + E[Y] \quad \text{(întotdeauna)},
```
```math
\mathrm{Var}[X + Y] = \mathrm{Var}[X] + \mathrm{Var}[Y] \quad \text{(dacă } X, Y \text{ sînt independente)} .
```
Se adună **varianțele**, nu deviațiile standard: ``\sigma_{X+Y} = \sqrt{\sigma_X^2 + \sigma_Y^2}``.

**Suma și media de selecție.** Fie ``X_1, X_2, \dots, X_n`` independente și cu aceeași distribuție (*i.i.d.*), cu media ``\mu`` și varianța ``\sigma^2``: ``n`` observații repetate ale aceleiași mărimi. Pentru suma ``S_n = X_1 + \dots + X_n`` și media de selecție ``\overline{X}_n = \frac{S_n}{n}``:
```math
E[S_n] = n\mu, \qquad \mathrm{Var}[S_n] = n\sigma^2, \qquad E\left[\overline{X}_n\right] = \mu, \qquad \mathrm{Var}\left[\overline{X}_n\right] = \frac{\sigma^2}{n} .
```
Deviația standard a mediei de selecție,
```math
\sigma_{\overline{X}} = \frac{\sigma}{\sqrt{n}} ,
```
se numește **eroarea standard**. Media de selecție are aceeași medie ca o singură observație, dar este de ``\sqrt{n}`` ori mai puțin împrăștiată.

*Exemple:*
* O variabilă **Bernoulli** (``1`` cu probabilitatea ``p``, ``0`` cu probabilitatea ``1 - p``) are ``E = p`` și ``\mathrm{Var} = p - p^2 = p(1 - p)``. Binomiala este suma a ``n`` variabile Bernoulli independente, de aici ``E = n\,p`` și ``\mathrm{Var} = n\,p\,(1 - p)`` (Cursul 11). Proporția succeselor ``\hat{p} = X/n`` are eroarea standard ``\sqrt{p(1 - p)/n}``.
* Distribuția Erlang este suma a ``n`` exponențiale: ``E = n/\lambda``, ``\mathrm{Var} = n/\lambda^2`` (Cursul 12).
* **Stochasticitatea demografică.** Dacă ``N`` femele au, independent, un număr de pui cu media ``\mu`` și deviația standard ``\sigma``, numărul total de pui are media ``N\mu`` și deviația standard ``\sigma\sqrt{N}``. Abaterea **relativă** ``\frac{\sigma}{\mu\sqrt{N}}`` este mare pentru populații mici și neglijabilă pentru populații mari. De aceea modelele deterministe din Cursurile 2–10 descriu bine populațiile mari, iar populațiile mici pot dispărea doar din cauza hazardului.

### ✅ Verificare rapidă
O femelă depune în medie ``4`` ouă, cu deviația standard ``1.5``. Care sînt media și deviația standard a numărului total de ouă depuse de ``100`` de femele, independent? Dar ale numărului mediu de ouă pe femelă?
"""

# ╔═╡ 22bd7865-3907-45b7-bf67-943e27346e1d
hint(md"Totalul: media ``400``, varianța ``100 \cdot 1.5^2 = 225``, deviația standard ``15`` (nu ``150``!). Media pe femelă: media ``4``, deviația standard ``1.5/\sqrt{100} = 0.15``.")

# ╔═╡ d8eec0df-1947-4c6e-adfc-a66ab8687758
md"""
## ⚖️ 2. Legea numerelor mari
### 2.1. Inegalitatea lui Cebîșev
Pentru orice variabilă aleatoare ``X`` cu media ``\mu`` și varianța ``\sigma^2`` și pentru orice ``\varepsilon > 0``,
```math
P\left(\lvert X - \mu\rvert \ge \varepsilon\right) \le \frac{\sigma^2}{\varepsilon^2} .
```
*Demonstrație (cazul discret).* În suma care definește varianța păstrăm doar valorile cu ``\lvert x_i - \mu\rvert \ge \varepsilon``, pentru care ``(x_i - \mu)^2 \ge \varepsilon^2``:
```math
\sigma^2 = \sum_i (x_i - \mu)^2\,p(x_i) \ge \sum_{\lvert x_i - \mu\rvert \ge \varepsilon} (x_i - \mu)^2\,p(x_i) \ge \varepsilon^2 \sum_{\lvert x_i - \mu\rvert \ge \varepsilon} p(x_i) = \varepsilon^2\,P\left(\lvert X - \mu\rvert \ge \varepsilon\right) .
```
Cu ``\varepsilon = 2\sigma``: cel mult ``\frac14`` din valori sînt la mai mult de ``2`` deviații standard de medie, **oricare ar fi distribuția**. Pentru distribuția normală proporția este mult mai mică (``5\%``, Cursul 11): inegalitatea este grosieră, dar universală.

### 2.2. Legea numerelor mari
Aplicăm inegalitatea lui Cebîșev mediei de selecție, care are media ``\mu`` și varianța ``\frac{\sigma^2}{n}``:
```math
P\left(\left\lvert \overline{X}_n - \mu\right\rvert \ge \varepsilon\right) \le \frac{\sigma^2}{n\,\varepsilon^2} \xrightarrow[n \to \infty]{} 0 .
```
> **Legea numerelor mari.** Dacă ``X_1, X_2, \dots`` sînt i.i.d. cu media ``\mu`` (și varianța finită), atunci, pentru orice ``\varepsilon > 0``, ``P\left(\left\lvert \overline{X}_n - \mu\right\rvert \ge \varepsilon\right) \to 0`` cînd ``n \to \infty``: media de selecție **converge în probabilitate** la ``\mu``.

**Caz particular (Jakob Bernoulli, 1713).** Fie ``X_i = 1`` dacă un eveniment ``E`` se produce la a ``i``-a repetiție a experimentului și ``0`` altfel. Atunci ``\overline{X}_n`` este **frecvența relativă** a lui ``E``, iar ``\mu = P(E)``: frecvența relativă converge la probabilitate. Aceasta justifică interpretarea frecvențială din Cursul 11.

### 🎛️ Experimentați
Fiecare curbă urmărește media primelor ``n`` observații dintr-o distribuție (axa ``n`` este logaritmică). Banda gri este ``\mu \pm 2\sigma/\sqrt{n}``.

Distribuția: $(@bind dist_lln PlutoUI.Select(["bern" => "Bernoulli(1/4): descendent aa (Mendel)", "exp" => "exponențială cu media 2 (timpi de așteptare)", "pois" => "Poisson(4) (plante pe cadran)", "cauchy" => "Cauchy (fără medie!)"]))

Numărul de curbe: $(@bind ntraj_lln PlutoUI.Slider(1:1:20, show_value=true, default=5)) ``\quad`` $(@bind resim_lln PlutoUI.Button("Simulează din nou"))
"""

# ╔═╡ 0e58cb89-d95c-454c-bcff-1aa5e8ec8180
let
	resim_lln
	d = Dict("bern" => Bernoulli(0.25), "exp" => Exponential(2.0), "pois" => Poisson(4.0),
		"cauchy" => Cauchy(0.0, 1.0))[dist_lln]
	lim = Dict("bern" => (0, 1), "exp" => (0, 6), "pois" => (1, 7), "cauchy" => (-6, 6))[dist_lln]
	N = 10_000
	n = 1:N
	μ = dist_lln == "cauchy" ? 0.0 : mean(d)   # Cauchy: centrul de simetrie (media nu există)

	fig = Figure(size = (1000, 470))
	ax = Axis(fig[1, 1], xscale = log10, limits = (1, N, lim...),
		title = "Media primelor n observații",
		subtitle = dist_lln == "cauchy" ? "distribuția Cauchy nu are medie: legea numerelor mari nu se aplică" :
			@sprintf("μ = %.2f,  σ = %.2f;  eroarea standard σ/√n: %.3f pentru n = 100,  %.4f pentru n = 10 000",
				μ, std(d), std(d) / 10, std(d) / 100),
		xlabel = "Numărul de observații n", ylabel = "Media de selecție")
	if dist_lln != "cauchy"
		σ = std(d)
		band!(ax, n, μ .- 2σ ./ sqrt.(n), μ .+ 2σ ./ sqrt.(n), color = (:gray60, 0.3))
	end
	hlines!(ax, μ, color = :black, linestyle = :dash, linewidth = 2)
	for j in 1:ntraj_lln
		x = rand(d, N)
		lines!(ax, n, cumsum(x) ./ n, linewidth = 1.5, color = (Makie.wong_colors()[mod1(j, 7)], 0.85))
	end
	fig
end

# ╔═╡ 0ee88346-cca2-4401-b609-e1214dfa75f3
md"""
### 🤔 Ce am observat?
* La început curbele sînt foarte diferite; cu timpul toate intră în bandă și se apropie de ``\mu``. Pentru ``n`` dat, aproximativ ``95\%`` dintre curbe sînt în bandă.
* Banda se îngustează ca ``1/\sqrt{n}``: pentru o precizie de ``10`` ori mai bună trebuie de ``100`` de ori mai multe observații.
* Pentru distribuția **Cauchy** curbele nu se stabilizează niciodată: din cînd în cînd apare o valoare uriașă care mută media. Legea numerelor mari cere ca media să existe. Distribuțiile cu „cozi grele” apar în ecologie, de exemplu la distanțele de dispersie a semințelor (cîteva semințe ajung foarte departe).

### 2.3. Exemplu: cît de credibil este un studiu?
Nivelul antigenului specific prostatei (PSA) se măsoară după operația pentru cancer de prostată; o creștere peste ``0.5`` ng/ml indică o recidivă.
* **Studiul mare:** din ``429`` de pacienți urmăriți ``5`` ani, ``8\%`` au avut o creștere.
* **Studiul mic:** din ``30`` de pacienți, ``3`` (``10\%``) au avut o creștere.

Contrazice studiul mic pe cel mare? Erorile standard ale proporțiilor sînt
```math
\sqrt{\frac{0.08 \cdot 0.92}{429}} \approx 0.013, \qquad \sqrt{\frac{0.10 \cdot 0.90}{30}} \approx 0.055 .
```
Diferența de ``2\%`` este mai mică decît jumătate din eroarea standard a studiului mic: cu doar ``30`` de pacienți, o proporție observată de ``10\%`` este perfect compatibilă cu o proporție reală de ``8\%`` (sau de ``3\%``, sau de ``18\%``). Studiul mare este de ``\sqrt{429/30} \approx 3.8`` ori mai precis.

### ✅ Verificare rapidă
Cîți descendenți ar fi trebuit să numere Mendel pentru ca eroarea standard a frecvenței genotipului ``aa`` (``p = \frac14``) să fie sub ``1\%``?
"""

# ╔═╡ 17afc90e-835e-4d1f-8244-32a9832d0ad0
hint(md"Cerem ``\sqrt{\frac{\frac14 \cdot \frac34}{n}} \le 0.01``, adică ``n \ge \frac{0.1875}{0.0001} = 1875`` de descendenți.")

# ╔═╡ a6889ba7-ff0f-4491-9d1a-8c1616fdbaa9
md"""
## 🔔 3. Teorema limită centrală
Legea numerelor mari spune **unde** ajunge media de selecție (la ``\mu``). Teorema limită centrală spune **cum** fluctuează ea în jurul lui ``\mu``.

> **Teorema limită centrală.** Fie ``X_1, X_2, \dots`` i.i.d., cu media ``\mu`` și varianța ``\sigma^2`` finită. Atunci variabila standardizată
> ```math
> Z_n = \frac{S_n - n\mu}{\sigma\sqrt{n}} = \frac{\overline{X}_n - \mu}{\sigma/\sqrt{n}}
> ```
> are, pentru ``n`` mare, aproximativ distribuția normală standard ``\mathcal{N}(0, 1)``: ``P(a \le Z_n \le b) \to \int_a^b \frac{1}{\sqrt{2\pi}}e^{-z^2/2}\,dz``, **oricare ar fi distribuția lui** ``X_i``.

În practică: pentru ``n`` mare,
```math
\overline{X}_n \approx \mathcal{N}\left(\mu, \frac{\sigma}{\sqrt{n}}\right), \qquad S_n \approx \mathcal{N}\left(n\mu, \sigma\sqrt{n}\right) .
```
Teorema rămîne adevărată (în condiții tehnice) și pentru sume de efecte independente care **nu** au aceeași distribuție, dacă niciunul nu domină suma. De aceea sînt aproximativ normale **trăsăturile poligenice** (înălțimea, masa la naștere: contribuțiile multor gene și factori de mediu), **erorile de măsurare** (suma multor perturbații mici) și mediile eșantioanelor mari, chiar dacă mărimea măsurată este asimetrică.

### 🎛️ Experimentați
În stînga, distribuția unei singure observații. În dreapta, histograma a ``10\,000`` de medii de selecție, fiecare calculată din ``n`` observații, și densitatea normală ``\mathcal{N}(\mu, \sigma/\sqrt{n})`` (roșu). Pentru paraziți, fiecare observație este o libelulă aleasă la întîmplare din cele ``20``.

Distribuția: $(@bind dist_clt PlutoUI.Select(["exp" => "exponențială (timpi de așteptare)", "unif" => "uniformă pe [0, 1]", "bern" => "Bernoulli(0.1) (o mutație rară)", "weib" => "Weibull k = 0.6 (supraviețuire de tip III)", "paraziti" => "paraziții de pe libelule (Cursul 11)"]))

Mărimea eșantionului ``n``: $(@bind n_clt PlutoUI.Slider([1, 2, 3, 5, 10, 20, 30, 50, 100], show_value=true, default=5))
"""

# ╔═╡ 1263cc6e-ba0d-4105-9566-b7126948c364
let
	d = Dict("exp" => Exponential(1.0), "unif" => Uniform(0, 1), "bern" => Bernoulli(0.1),
		"weib" => Weibull(0.6, 1.0), "paraziti" => empirica(parazitii))[dist_clt]
	n = n_clt
	μ, σ = mean(d), std(d)
	medii = [mean(rand(d, n)) for _ in 1:10_000]

	fig = Figure(size = (1100, 440))
	ax1 = Axis(fig[1, 1], title = "O singură observație",
		subtitle = @sprintf("μ = %.3f,  σ = %.3f,  asimetria = %.2f", μ, σ, skewness(d)),
		xlabel = "x", ylabel = "Probabilitatea / densitatea")
	if d isa DiscreteDistribution
		v = support(d)
		barplot!(ax1, collect(v), pdf.(d, v), color = (:teal, 0.6), strokecolor = :black, strokewidth = 0.5,
			width = dist_clt == "bern" ? 0.3 : 1.5)
	else
		xs = range(minimum(d), quantile(d, 0.99), length = 500)[2:end]
		lines!(ax1, xs, pdf.(d, xs), color = :teal, linewidth = 3)
		ylims!(ax1, 0, min(1.1 * maximum(pdf.(d, xs)), 3))
	end

	lo, hi = extrema(medii)
	if d isa DiscreteDistribution
		# mediile iau valori multiple de 1/n: clase centrate pe aceste valori
		w = max(1, ceil((hi - lo) / 60 * n)) / n
		bins = (lo - w / 2):w:(hi + w)
	else
		bins = range(lo, hi, length = 60)
	end
	ax2 = Axis(fig[1, 2], title = "Media a n = $n observații (10 000 de eșantioane)",
		subtitle = @sprintf("media = %.3f,  deviația standard = %.3f (σ/√n = %.3f),  asimetria = %.2f",
			mean(medii), std(medii), σ / sqrt(n), skewness(medii)),
		xlabel = "Media de selecție", ylabel = "Densitatea")
	hist!(ax2, medii, bins = bins, normalization = :pdf, color = (:steelblue, 0.4),
		strokecolor = (:steelblue, 0.7), strokewidth = 0.5)
	xs2 = range(lo, hi, length = 500)
	lines!(ax2, xs2, pdf.(Normal(μ, σ / sqrt(n)), xs2), color = :crimson, linewidth = 3)
	fig
end

# ╔═╡ b835cfe1-ff53-41d9-a769-84c94c0d59ef
md"""
### 🤔 Ce am observat?
* Pentru ``n = 1`` histograma reproduce distribuția inițială. Cînd ``n`` crește, ea devine un clopot centrat în ``\mu``, cu lățimea ``\sigma/\sqrt{n}``, **oricare ar fi distribuția inițială**.
* Viteza depinde de asimetrie: pentru distribuția uniformă (simetrică) clopotul apare deja la ``n = 3``; pentru exponențială trebuie ``n \approx 30``; pentru Bernoulli(``0.1``) și Weibull cu ``k = 0.6`` (foarte asimetrice) chiar mai mult. Asimetria mediilor scade ca ``1/\sqrt{n}``. Regula „``n \ge 30`` ajunge” este doar orientativă.
* Pentru paraziți distribuția unei singure libelule este neregulată, cu valori grupate la ``0``–``15`` și la ``55``–``60``, dar media încărcăturii parazitare a ``20`` de gazde are deja o distribuție aproape normală. De aceea putem face calcule cu mediile chiar dacă datele individuale sînt departe de normalitate (secțiunea 3.2).
* Pentru variabile discrete mediile iau doar valori multiple de ``1/n``: histograma este „în trepte”, dar înfășurătoarea ei este tot clopotul normal.

### 3.1. Aproximarea normală a binomialei și a distribuției Poisson
Binomiala ``\mathrm{Bin}(n, p)`` este suma a ``n`` variabile Bernoulli independente, deci, după teorema limită centrală (de Moivre, 1733; Laplace, 1812),
```math
\mathrm{Bin}(n, p) \approx \mathcal{N}\left(n\,p,\ \sqrt{n\,p\,(1 - p)}\right), \qquad \text{dacă } n\,p\,(1 - p) \gtrsim 10 .
```
Binomiala ia doar valori întregi, iar fiecare bară de lățime ``1`` este centrată pe un întreg; de aceea aproximăm ``P(X \le k)`` prin aria de sub clopot pînă la ``k + \frac12`` (**corecția de continuitate**):
```math
P(X \le k) \approx \Phi\left(\frac{k + \frac12 - n\,p}{\sqrt{n\,p\,(1 - p)}}\right) ,
```
unde ``\Phi(z) = P(Z \le z)`` este funcția de repartiție a normalei standard. La fel, ``\mathrm{Poisson}(\lambda)`` este suma a ``n`` variabile ``\mathrm{Poisson}(\lambda/n)`` independente, deci ``\mathrm{Poisson}(\lambda) \approx \mathcal{N}(\lambda, \sqrt{\lambda})`` pentru ``\lambda`` mare.

### 🎛️ Experimentați
Barele portocalii formează ``P(X \le k)``, comparată cu aproximarea normală.

``n``: $(@bind n_dm PlutoUI.Slider(5:5:200, show_value=true, default=40)) ``\quad p``: $(@bind p_dm PlutoUI.Slider(0.05:0.05:0.95, show_value=true, default=0.6)) ``\quad k``: $(@bind k_dm PlutoUI.Slider(0:1:200, show_value=true, default=20))
"""

# ╔═╡ 2359ccfe-6d48-43c5-871d-a1f7885e4f53
let
	n, p = n_dm, p_dm
	k = min(k_dm, n)
	d = Binomial(n, p)
	μ, σ = n * p, sqrt(n * p * (1 - p))
	N = Normal(μ, σ)
	x1, x2 = max(-1, floor(μ - 5σ)), min(n + 1, ceil(μ + 5σ))

	fig = Figure(size = (1000, 460))
	ax = Axis(fig[1, 1], title = "Bin($n, $p) și N(n p, √(n p (1 − p))) = N($(round(μ, digits = 1)), $(round(σ, digits = 2)))",
		subtitle = @sprintf("P(X ≤ %d): exact %.4f;  normala cu corecția de continuitate %.4f;  fără corecție %.4f;   n p (1 − p) = %.1f",
			k, cdf(d, k), cdf(N, k + 0.5), cdf(N, k), σ^2),
		xlabel = "Numărul de succese", ylabel = "P(X = k)", limits = (x1, x2, 0, nothing))
	stinga, dreapta = 0:k, (k + 1):n
	barplot!(ax, collect(stinga), pdf.(d, stinga), color = (:darkorange, 0.7), strokecolor = :black, strokewidth = 0.5)
	isempty(dreapta) || barplot!(ax, collect(dreapta), pdf.(d, dreapta), color = (:teal, 0.4),
		strokecolor = :black, strokewidth = 0.5)
	xs = range(x1, x2, length = 600)
	lines!(ax, xs, pdf.(N, xs), color = :crimson, linewidth = 3)
	vlines!(ax, k + 0.5, color = :black, linestyle = :dash)
	fig
end

# ╔═╡ 9d07300f-4f93-4822-a1f4-9892d731e56d
md"""
### 🤔 Ce am observat?
* Cînd ``n\,p\,(1 - p)`` este mare, clopotul trece prin vîrfurile barelor, iar cele două probabilități coincid pînă la a doua-a treia zecimală.
* Pentru ``p`` aproape de ``0`` sau de ``1`` și ``n`` mic binomiala este asimetrică, iar aproximarea este proastă (clopotul dă probabilitate pozitivă și valorilor negative).
* Corecția de continuitate contează mult pentru ``n`` mic și aproape deloc pentru ``n`` mare.

### ✅ Verificare rapidă
Din ``1000`` de descendenți ai încrucișării ``Aa \times Aa``, între ce limite se află, cu probabilitatea de aproximativ ``95\%``, numărul descendenților ``aa``?
"""

# ╔═╡ d657f9a0-151e-4d8f-90c9-d63d7356bcf0
hint(md"``X \sim \mathrm{Bin}(1000, \frac14)``, cu media ``250`` și deviația standard ``\sqrt{1000 \cdot \frac14 \cdot \frac34} = \sqrt{187.5} \approx 13.7``. Cu regula ``95\%`` (``\pm 2\sigma``): între aproximativ ``223`` și ``277``. Un rezultat de ``300`` ar fi la ``3.65\sigma`` de medie: foarte puțin probabil dacă legea lui Mendel este adevărată.")

# ╔═╡ a280414c-0b38-49bd-824b-e3531cd8d623
md"""
### 3.2. Intervale de încredere
Media ``\mu`` a unei populații este de obicei necunoscută (masa medie a unei specii, durata medie de viață, prevalența unei boli) și o estimăm prin media ``\overline{x}`` a unui eșantion. Cît de departe poate fi ``\overline{x}`` de ``\mu``? După teorema limită centrală, ``\overline{X}_n`` este aproximativ ``\mathcal{N}(\mu, \sigma/\sqrt{n})``, deci
```math
P\left(\mu - 1.96\frac{\sigma}{\sqrt{n}} \le \overline{X}_n \le \mu + 1.96\frac{\sigma}{\sqrt{n}}\right) \approx 0.95 ,
```
sau, echivalent, ``P\left(\overline{X}_n - 1.96\frac{\sigma}{\sqrt{n}} \le \mu \le \overline{X}_n + 1.96\frac{\sigma}{\sqrt{n}}\right) \approx 0.95``. Înlocuind ``\sigma`` (necunoscută) cu deviația standard ``s`` a eșantionului, obținem **intervalul de încredere de** ``95\%`` pentru ``\mu``:
```math
\overline{x} \pm 1.96\,\frac{s}{\sqrt{n}} .
```
Pentru o proporție (un eveniment observat de ``k`` ori din ``n``, ``\hat{p} = k/n``):
```math
\hat{p} \pm 1.96\,\sqrt{\frac{\hat{p}\,(1 - \hat{p})}{n}} .
```
Pentru alt nivel de încredere ``1 - \alpha`` înlocuim ``1.96`` cu ``z`` astfel încît ``P(\lvert Z\rvert \le z) = 1 - \alpha`` (``z = 1.645`` pentru ``90\%``, ``z = 2.576`` pentru ``99\%``).

**Interpretare.** ``\mu`` este un număr fix, iar intervalul este **aleator** (depinde de eșantion). „Încredere de ``95\%``” înseamnă că metoda produce intervale care îl conțin pe ``\mu`` pentru aproximativ ``95\%`` dintre eșantioane.

### 🎛️ Experimentați
Durata de viață a adulților unei specii cu mortalitate constantă este exponențială, cu media (necunoscută cercetătorului) ``\mu = 5`` ani (Cursul 12). Cincizeci de echipe marchează fiecare cîte ``n`` adulți și calculează intervalul de încredere pentru ``\mu``. Intervalele roșii nu conțin valoarea adevărată.

Mărimea eșantionului ``n``: $(@bind n_ci PlutoUI.Slider([5, 10, 20, 50, 100, 400], show_value=true, default=20)) ``\quad`` Nivelul de încredere: $(@bind nivel_ci PlutoUI.Select([0.8 => "80%", 0.9 => "90%", 0.95 => "95%", 0.99 => "99%"], default = 0.95)) ``\quad`` $(@bind resim_ci PlutoUI.Button("Simulează din nou"))
"""

# ╔═╡ 017d6f87-872d-46ac-8d8f-c63afa4ac3f2
let
	resim_ci
	d, μ, M = Exponential(5.0), 5.0, 50
	z = quantile(Normal(), 1 - (1 - nivel_ci) / 2)
	intervale = map(1:M) do _
		x = rand(d, n_ci)
		e = z * std(x) / sqrt(n_ci)
		(mean(x) - e, mean(x), mean(x) + e)
	end
	contine = [a <= μ <= b for (a, _, b) in intervale]
	culori = [c ? :royalblue : :crimson for c in contine]

	fig = Figure(size = (950, 600))
	ax = Axis(fig[1, 1], title = "Intervale de încredere de $(round(Int, 100nivel_ci))% pentru durata medie de viață (n = $n_ci)",
		subtitle = @sprintf("%d din %d intervale conțin valoarea adevărată μ = 5 ani;  z = %.3f", count(contine), M, z),
		xlabel = "Durata medie de viață (ani)", ylabel = "Eșantionul", limits = (0, 12, 0, M + 1))
	for (j, (a, m, b)) in enumerate(intervale)
		lines!(ax, [a, b], [j, j], color = culori[j], linewidth = 2.5)
	end
	scatter!(ax, [m for (_, m, _) in intervale], 1:M, color = culori, markersize = 7)
	vlines!(ax, μ, color = :black, linestyle = :dash, linewidth = 2)
	fig
end

# ╔═╡ 0a46e778-79bc-467d-ad72-ceb6041f7abc
md"""
### 🤔 Ce am observat?
* Pentru ``n = 20`` și ``95\%``, aproximativ ``2``–``4`` intervale din ``50`` ratează valoarea adevărată (la fiecare simulare un număr ușor diferit).
* Mărind ``n`` intervalele se îngustează (lungimea lor este proporțională cu ``1/\sqrt{n}``), dar proporția celor care conțin ``\mu`` rămîne aproximativ aceeași: precizia crește, nivelul de încredere nu se schimbă.
* Un nivel de încredere mai mare dă intervale mai lungi: siguranța se plătește cu precizie.
* Pentru ``n = 5`` mai multe intervale decît ar trebui ratează ``\mu``: teorema limită centrală este doar o aproximare, proastă pentru eșantioane mici dintr-o distribuție asimetrică. Pentru eșantioane mici se folosește distribuția **Student** în locul celei normale.

### ✅ Verificare rapidă
Pentru cele ``20`` de libelule, ``\overline{x} = 27.45`` și ``s \approx 20.5``. Calculați intervalul de încredere de ``95\%`` pentru numărul mediu de paraziți pe libelulă.
"""

# ╔═╡ b1d229ac-c45c-4eca-aa85-aab8ec874203
hint(md"Eroarea standard este ``20.5/\sqrt{20} \approx 4.58``, deci intervalul este ``27.45 \pm 1.96 \cdot 4.58 = 27.45 \pm 8.98``, adică aproximativ ``[18.5,\ 36.4]``. Pentru un eșantion atît de mic, distribuția Student cu ``19`` grade de libertate dă ``2.09`` în loc de ``1.96``, deci un interval puțin mai lung, ``[17.9,\ 37.0]``.")

# ╔═╡ 85320641-a506-4b65-a7c2-1317ddaa3492
md"""
## 📝 4. Recapitulare și exerciții

### 🧠 Recapitulare
- ➕ Pentru variabile independente mediile și **varianțele** se adună. Media a ``n`` observații i.i.d. are media ``\mu`` și **eroarea standard** ``\sigma/\sqrt{n}``.
- 📏 **Cebîșev:** ``P(\lvert X - \mu\rvert \ge \varepsilon) \le \sigma^2/\varepsilon^2``, pentru orice distribuție.
- ⚖️ **Legea numerelor mari:** ``\overline{X}_n \to \mu``; în particular, frecvența relativă a unui eveniment tinde la probabilitatea lui. Precizia crește ca ``\sqrt{n}``.
- 🔔 **Teorema limită centrală:** ``\overline{X}_n \approx \mathcal{N}(\mu, \sigma/\sqrt{n})`` și ``S_n \approx \mathcal{N}(n\mu, \sigma\sqrt{n})`` pentru ``n`` mare, oricare ar fi distribuția observațiilor. Ea explică de ce sumele multor efecte mici sînt aproximativ normale.
- 🎯 **Aproximări:** ``\mathrm{Bin}(n, p) \approx \mathcal{N}(np, \sqrt{np(1 - p)})`` (cu corecția de continuitate), ``\mathrm{Poisson}(\lambda) \approx \mathcal{N}(\lambda, \sqrt{\lambda})``.
- 📐 **Intervale de încredere de** ``95\%``: ``\overline{x} \pm 1.96\,s/\sqrt{n}`` pentru o medie, ``\hat{p} \pm 1.96\sqrt{\hat{p}(1 - \hat{p})/n}`` pentru o proporție.

| Rezultat | Formula | Exemplu biologic |
| :--- | :--- | :--- |
| **Eroarea standard** | ``\sigma_{\overline{X}} = \sigma/\sqrt{n}`` | stochasticitatea demografică |
| **Inegalitatea lui Cebîșev** | ``P(\lvert X - \mu\rvert \ge \varepsilon) \le \sigma^2/\varepsilon^2`` | margini pentru orice distribuție |
| **Legea numerelor mari** | ``P(\lvert \overline{X}_n - \mu\rvert \ge \varepsilon) \to 0`` | frecvențele lui Mendel |
| **Teorema limită centrală** | ``\frac{\overline{X}_n - \mu}{\sigma/\sqrt{n}} \approx \mathcal{N}(0, 1)`` | trăsăturile poligenice |
| **Interval de încredere** | ``\overline{x} \pm 1.96\,s/\sqrt{n}`` | încărcătura parazitară medie |

---
### ✍️ Exerciții
**Exercițiul 1 (stochasticitatea demografică).** Numărul de pui ai unei femele într-un an are media ``1.3`` și varianța ``1.01`` (Cursul 12, Exercițiul 1), independent de celelalte femele.

a) Calculați media și deviația standard a numărului total de pui pentru o populație de ``10`` femele și pentru una de ``1000`` de femele.

b) Calculați, în ambele cazuri, deviația standard relativă. Pentru care populație este un model determinist mai potrivit?

c) Folosind teorema limită centrală, estimați probabilitatea ca ``1000`` de femele să aibă împreună mai puțin de ``1250`` de pui.
"""

# ╔═╡ 9a4f4e77-7fa3-4fac-836a-b340da8afb59
hint(md"a) ``N = 10``: media ``13``, deviația standard ``\sqrt{10 \cdot 1.01} \approx 3.18``. ``N = 1000``: media ``1300``, deviația standard ``\sqrt{1010} \approx 31.8``. b) ``3.18/13 \approx 24\%`` față de ``31.8/1300 \approx 2.4\%``: pentru populația mare fluctuațiile sînt neglijabile și un model determinist este potrivit. c) ``z = (1250 - 1300)/31.8 \approx -1.57``, deci ``P \approx \Phi(-1.57) \approx 0.06``.")

# ╔═╡ ad102193-a8c9-4589-877b-63a184301da8
md"""
**Exercițiul 2 (Cebîșev și teorema limită centrală).** Media a ``n = 100`` de durate de viață exponențiale, cu ``\mu = \sigma = 5`` ani.

a) Folosiți inegalitatea lui Cebîșev pentru a mărgini probabilitatea ca media de selecție să difere de ``5`` cu cel puțin ``1`` an.

b) Estimați aceeași probabilitate cu teorema limită centrală.

c) Comparați cu simularea de mai jos.
"""

# ╔═╡ 0bb5dd7c-2e31-4544-9d79-f22175f8f417
# EXERCIȚIUL 2: 100 000 de medii a cîte 100 de observații
let
	medii = [mean(rand(Exponential(5.0), 100)) for _ in 1:100_000]
	(simulare = mean(abs.(medii .- 5) .>= 1), Cebisev = 25 / (100 * 1^2),
		normala = 2 * ccdf(Normal(), 1 / 0.5))
end

# ╔═╡ b8474275-9a99-48d5-ae9f-852f9bbe01be
hint(md"a) ``\frac{\sigma^2}{n\varepsilon^2} = \frac{25}{100 \cdot 1} = 0.25``. b) Eroarea standard este ``5/\sqrt{100} = 0.5``, deci ``\varepsilon = 1`` înseamnă ``2`` erori standard: ``P \approx 2(1 - \Phi(2)) \approx 0.046``. c) Simularea dă aproximativ ``0.044``. Inegalitatea lui Cebîșev este adevărată, dar de ``5`` ori prea pesimistă; teorema limită centrală dă o estimare aproape exactă.")

# ╔═╡ 6774c9ac-a9c4-4ee0-855a-ab36bc93d54a
md"""
**Exercițiul 3 (datele lui Mendel).** În experimentul său cu forma semințelor de mazăre, Mendel a obținut, în a doua generație, ``5474`` de semințe netede și ``1850`` de semințe zbîrcite, în total ``7324``. Teoria prezice că o sămînță este zbîrcită (``aa``) cu probabilitatea ``\frac14``.

a) Calculați numărul așteptat de semințe zbîrcite și deviația standard. La cîte deviații standard de valoarea așteptată se află rezultatul lui Mendel?

b) Calculați intervalul de încredere de ``95\%`` pentru proporția semințelor zbîrcite. Conține el valoarea ``\frac14``?
"""

# ╔═╡ 356b56fd-b812-43ad-89e4-8d73858d98e7
# EXERCIȚIUL 3
let
	n, k = 7324, 1850
	p̂ = k / n
	e = 1.96 * sqrt(p̂ * (1 - p̂) / n)
	(asteptat = n / 4, deviatia_standard = sqrt(n * 1/4 * 3/4), z = (k - n / 4) / sqrt(n * 1/4 * 3/4),
		proportia = p̂, interval_95 = (p̂ - e, p̂ + e))
end

# ╔═╡ 3e67e977-737b-416b-be38-dc873d1007ae
hint(md"a) Valoarea așteptată este ``7324/4 = 1831``, iar deviația standard ``\sqrt{7324 \cdot \frac14 \cdot \frac34} \approx 37.1``. Mendel a obținut ``1850``, la ``19/37.1 \approx 0.51`` deviații standard: o abatere foarte obișnuită. b) ``\hat{p} \approx 0.2526`` și ``1.96\sqrt{0.2526 \cdot 0.7474/7324} \approx 0.0100``, deci intervalul este ``[0.243,\ 0.263]``, care conține ``0.25``. (R. A. Fisher a observat în 1936 că datele lui Mendel, luate împreună, sînt chiar **prea** apropiate de valorile teoretice.)")

# ╔═╡ 6b5223d9-8e9d-4120-a2a2-ffa127105859
md"""
**Exercițiul 4 (mărimea eșantionului).** Vrem să estimăm proporția căpușelor infectate cu bacteria bolii Lyme (*Borrelia*) dintr-o pădure, cu o marjă de eroare de ``\pm 3\%`` la nivelul de încredere de ``95\%``.

a) Studiile anterioare sugerează o proporție de aproximativ ``20\%``. Cîte căpușe trebuie analizate?

b) Cîte căpușe trebuie analizate dacă nu știm nimic despre proporție? *(Indicație: pentru ce ``p`` este ``p(1 - p)`` maxim?)*

c) De cîte ori crește mărimea eșantionului dacă vrem o marjă de ``\pm 1\%``?
"""

# ╔═╡ c780892c-e28f-4a4f-bed0-9cb073733930
hint(md"a) Cerem ``1.96\sqrt{p(1 - p)/n} \le 0.03``, adică ``n \ge \frac{1.96^2 \cdot 0.2 \cdot 0.8}{0.03^2} \approx 683`` de căpușe. b) ``p(1 - p)`` este maxim pentru ``p = \frac12`` (valoarea ``\frac14``), deci ``n \ge \frac{1.96^2 \cdot 0.25}{0.0009} \approx 1068``. c) O marjă de ``3`` ori mai mică cere un eșantion de ``9`` ori mai mare.")

# ╔═╡ e1f154b9-1970-402e-a51d-73f1f559c601
md"""
**Exercițiul 5 (aproximarea normală a distribuției Poisson).** Numărul de plantule dintr-o parcelă mare are distribuția Poisson cu media ``100``.

a) Folosind aproximarea normală cu corecția de continuitate, estimați probabilitatea de a număra cel puțin ``120`` de plantule.

b) Comparați cu valoarea exactă, calculată mai jos.
"""

# ╔═╡ b115faf6-197a-43e4-9e88-30a6d2a13ad2
# EXERCIȚIUL 5: ccdf(d, k) = P(X > k)
let
	d = Poisson(100)
	(exact = ccdf(d, 119), aproximare_normala = ccdf(Normal(100, 10), 119.5))
end

# ╔═╡ 7056dee3-24fb-45a0-91fb-95a43f670041
hint(md"a) Media ``100``, deviația standard ``\sqrt{100} = 10``. ``P(X \ge 120) = P(X > 119.5) \approx 1 - \Phi(1.95) \approx 0.026``. b) Valoarea exactă este ``\approx 0.028``: distribuția Poisson este ușor asimetrică spre dreapta, așa că normala subestimează puțin coada din dreapta.")

# ╔═╡ f4e2f667-7403-4b23-ae1d-6093fd3adfe5
md"""
**Exercițiul 6 (mersul la întîmplare și difuzia).** Un animal se deplasează de-a lungul unui rîu: la fiecare pas merge ``1`` m în amonte sau în aval, cu probabilitatea ``\frac12``, independent de pașii anteriori. Fie ``X`` poziția după ``400`` de pași.

a) Calculați media și deviația standard a lui ``X``.

b) Estimați probabilitatea ca animalul să ajungă la cel puțin ``40`` m de punctul de plecare. Comparați cu simularea de mai jos.

c) De cîte ori mai mulți pași îi trebuie animalului pentru a se depărta, tipic, de ``2`` ori mai mult? Ce legătură are acest rezultat cu **difuzia**?
"""

# ╔═╡ 0c29a05b-5ca3-4694-a5d9-4a2b498d6be7
# EXERCIȚIUL 6: 10 000 de animale, fiecare cu 400 de pași de ±1 m
let
	pozitii = [sum(rand([-1, 1], 400)) for _ in 1:10_000]
	(media = mean(pozitii), deviatia_standard = std(pozitii),
		P_cel_putin_40m = mean(abs.(pozitii) .>= 40))
end

# ╔═╡ 5ca529cc-3453-438e-8c90-08c4eeb66603
hint(md"a) Un pas are media ``0`` și varianța ``1``, deci ``X`` are media ``0`` și deviația standard ``\sqrt{400} = 20`` m. b) ``40`` m înseamnă ``2`` deviații standard, deci ``P(\lvert X\rvert \ge 40) \approx 0.05``, în acord cu simularea. c) Distanța tipică crește ca ``\sqrt{n}``: pentru o distanță de ``2`` ori mai mare trebuie de ``4`` ori mai mulți pași. Aceasta este legea difuziei: un animal care se mișcă la întîmplare se depărtează proporțional cu ``\sqrt{t}``, nu cu ``t``; modelele de răspîndire a speciilor invazive pornesc de aici.")

# ╔═╡ Cell order:
# ╟─dd3b2f7f-6d70-41a7-b151-933a193ba411
# ╟─5ffbbe40-d20b-4aa9-8f86-86a3849a5f94
# ╟─1848b500-68ba-4be3-b2b0-2f39be3568d5
# ╟─3e7050ab-f070-4495-934b-6de3ec71d7ee
# ╟─e2b35daa-58bf-4849-b404-92eb0efbdcba
# ╟─acd54729-0972-4cec-81fc-9f3ad0e5db9b
# ╟─756d0bb1-d2c4-4be7-abf1-bd116a9bf4eb
# ╟─22bd7865-3907-45b7-bf67-943e27346e1d
# ╟─d8eec0df-1947-4c6e-adfc-a66ab8687758
# ╟─0e58cb89-d95c-454c-bcff-1aa5e8ec8180
# ╟─0ee88346-cca2-4401-b609-e1214dfa75f3
# ╟─17afc90e-835e-4d1f-8244-32a9832d0ad0
# ╟─a6889ba7-ff0f-4491-9d1a-8c1616fdbaa9
# ╟─1263cc6e-ba0d-4105-9566-b7126948c364
# ╟─b835cfe1-ff53-41d9-a769-84c94c0d59ef
# ╟─2359ccfe-6d48-43c5-871d-a1f7885e4f53
# ╟─9d07300f-4f93-4822-a1f4-9892d731e56d
# ╟─d657f9a0-151e-4d8f-90c9-d63d7356bcf0
# ╟─a280414c-0b38-49bd-824b-e3531cd8d623
# ╟─017d6f87-872d-46ac-8d8f-c63afa4ac3f2
# ╟─0a46e778-79bc-467d-ad72-ceb6041f7abc
# ╟─b1d229ac-c45c-4eca-aa85-aab8ec874203
# ╟─85320641-a506-4b65-a7c2-1317ddaa3492
# ╟─9a4f4e77-7fa3-4fac-836a-b340da8afb59
# ╟─ad102193-a8c9-4589-877b-63a184301da8
# ╠═0bb5dd7c-2e31-4544-9d79-f22175f8f417
# ╟─b8474275-9a99-48d5-ae9f-852f9bbe01be
# ╟─6774c9ac-a9c4-4ee0-855a-ab36bc93d54a
# ╠═356b56fd-b812-43ad-89e4-8d73858d98e7
# ╟─3e67e977-737b-416b-be38-dc873d1007ae
# ╟─6b5223d9-8e9d-4120-a2a2-ffa127105859
# ╟─c780892c-e28f-4a4f-bed0-9cb073733930
# ╟─e1f154b9-1970-402e-a51d-73f1f559c601
# ╠═b115faf6-197a-43e4-9e88-30a6d2a13ad2
# ╟─7056dee3-24fb-45a0-91fb-95a43f670041
# ╟─f4e2f667-7403-4b23-ae1d-6093fd3adfe5
# ╠═0c29a05b-5ca3-4694-a5d9-4a2b498d6be7
# ╟─5ca529cc-3453-438e-8c90-08c4eeb66603
