### A Pluto.jl notebook ###
# v1.0.4

#> [frontmatter]
#> title = "Cursul XI"
#> description = "Statistică descriptivă și probabilități"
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

# ╔═╡ a1b2c3d4-0000-4a00-8000-000000000000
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

# ╔═╡ a1b2c3d4-0000-4a00-8000-000000000001
WidthOverDocs()

# ╔═╡ 1b7fbb54-0a6f-43cd-97ae-60dc591c694f
begin
	# numărul de paraziți pe 20 de libelule (secțiunea 1.3)
	parazitii = [5, 0, 0, 54, 5, 12, 27, 24, 36, 5, 56, 43, 15, 42, 12, 62, 36, 34, 58, 23]

	# 25 de grupuri ocupaționale din Marea Britanie (secțiunea 2.2): indicele de fumat
	# și indicele de mortalitate prin cancer pulmonar (100 = media întregii populații)
	fumat = [77, 102, 115, 137, 91, 105, 117, 104, 87, 94, 107, 91, 116, 112, 100, 102, 113,
		76, 111, 110, 66, 93, 125, 88, 133]
	mortalitate = [84, 88, 128, 116, 104, 115, 123, 129, 79, 128, 86, 85, 155, 96, 120, 101,
		144, 60, 118, 139, 51, 113, 113, 104, 146]

	# dreapta celor mai mici pătrate y = a x + b
	function regresie(x, y)
		a = cov(x, y) / var(x)
		a, mean(y) - a * mean(x)
	end
	nothing
end

# ╔═╡ a1b2c3d4-0001-4a00-8000-000000000001
md"""
# 📊 Cursul 11 — Statistică descriptivă și probabilități
"""

# ╔═╡ 57e054f2-78bd-4145-8718-8731f3dd5498
md"""
## 🎯 Obiectivele lecției
1. Să rezumăm un set de date prin **tendința centrală** (media, mediana, modul) și prin **dispersie** (varianța, deviația standard, cuartilele) și să le vizualizăm (histogramă, diagramă cu mustăți).
2. Să descriem **relația dintre două variabile**: tabele de contingență pentru variabile categoriale, **coeficientul de corelație** și **dreapta de regresie** pentru variabile numerice; să deosebim corelația de cauzalitate.
3. Să **numărăm** cu regula produsului, aranjamente și combinări.
4. Să calculăm **probabilități**, **probabilități condiționate**, să folosim **formula probabilității totale** și **formula lui Bayes** (testele de diagnostic).
5. Să folosim primele **variabile aleatoare**: distribuția **binomială** (numărare) și distribuția **normală** (măsurători).
"""

# ╔═╡ 07f87902-ff5c-4bec-821e-9b5fbb26a560
md"""
## 🔁 0. Ce știm deja
* **Cursul 1:** datele companiei Hudson's Bay despre rîși și iepuri: numărul rîșilor este cunoscut din blănurile vîndute, numărul iepurilor a fost **estimat**. Datele reale sînt imprecise și variabile.
* **Cursul 3:** integrala ``\int_a^b f(x)\,dx`` este **aria** de sub grafic, aproximată prin sume Riemann; **valoarea medie** a lui ``f`` pe ``[a, b]`` este ``\frac{1}{b - a}\int_a^b f(x)\,dx``.
* **Cursul 4:** modelul logistic discret cu ``r = 3.9`` este **determinist**, dar imprevizibil pe termen lung (haos). Azi ne ocupăm de fenomene care sînt cu adevărat **aleatoare**.
* **Cursurile 5 și 7:** în modelul ursului negru „fiecare adult are **în medie** ``0.5`` pui femele”. O medie ascunde **variabilitatea**: unele ursoaice nu au niciun pui, altele au doi.
* **Cursurile 9 și 10:** concluziile unui model sînt credibile doar dacă nu depind de valori exacte ale parametrilor (stabilitatea structurală). Parametrii se **estimează din date**, deci sînt cunoscuți doar aproximativ.

**Două întrebări pentru azi:**
1. 📏 Cum rezumăm ``20`` sau ``20\,000`` de măsurători în cîteva numere și un grafic?
2. 🎲 Cum măsurăm incertitudinea: cît de probabil este un rezultat, și cum se schimbă această probabilitate cînd aflăm o informație nouă?
"""

# ╔═╡ a1b2c3d4-0002-4a00-8000-000000000002
md"""
## 📏 1. Statistică descriptivă
Statistica descriptivă rezumă datele măsurate pe un **eșantion** de indivizi (pacienți, libelule, celule, parcele de pădure). Proprietățile măsurate se numesc **variabile**.

### 1.1. Tipuri de variabile
* **Variabile categoriale (calitative):** indică apartenența la o categorie; operațiile aritmetice nu au sens (nu putem face media a două grupe de sînge).
  * **nominale**, fără o ordine naturală: specia, grupa de sînge, genotipul, prezența unei boli;
  * **ordinale**, cu o ordine naturală: stadiul de dezvoltare (ou, larvă, pupă, adult), clasa de abundență (rară, frecventă, dominantă), gradul unei boli.
* **Variabile numerice (cantitative):** rezultatul unei numărători sau al unei măsurători.
  * **discrete**, din numărare (valori întregi): numărul de paraziți pe o gazdă, numărul de ouă dintr-un cuib, numărul de mutații dintr-o secvență de ADN;
  * **continue**, din măsurare (orice valoare dintr-un interval): masa corporală, concentrația glucozei în sînge, temperatura apei.

### ✅ Verificare rapidă
De ce tip sînt variabilele: specia unui arbore; numărul de ouă dintr-un cuib; masa unui pui; clasa de vîrstă (pui, juvenil, adult); temperatura apei dintr-un lac; prezența sau absența unei specii într-o parcelă?
"""

# ╔═╡ 1ec6b65b-dcee-4845-b3f8-7d207d9e00b8
hint(md"Specia: categorială nominală. Numărul de ouă: numerică discretă. Masa: numerică continuă. Clasa de vîrstă: categorială ordinală. Temperatura: numerică continuă. Prezența sau absența: categorială nominală cu două valori (o variabilă **binară**); codificată cu ``1`` și ``0``, media ei este proporția parcelelor în care specia este prezentă.")

# ╔═╡ 0684c3db-fdd9-4c91-9801-f3bac7bfa73a
md"""
### 1.2. Tendința centrală și dispersia
Fie un eșantion de ``n`` valori ``x_1, x_2, \dots, x_n``.

**Unde este „centrul” datelor?**
* **Media** (aritmetică):
```math
\overline{x} = \frac{x_1 + x_2 + \dots + x_n}{n} = \frac1n\sum_{i=1}^n x_i .
```
Este analogul discret al valorii medii a unei funcții din Cursul 3 (suma înlocuiește integrala).
* **Mediana:** valoarea din mijloc, după ce ordonăm datele crescător (pentru ``n`` par, media celor două valori din mijloc). Jumătate din date sînt sub ea, jumătate deasupra.
* **Modul:** valoarea care apare cel mai des.

**Cît de împrăștiate sînt datele?**
* **Amplitudinea:** ``\max - \min``.
* **Varianța** și **deviația standard** (abaterea standard):
```math
s^2 = \frac{1}{n - 1}\sum_{i=1}^n \left(x_i - \overline{x}\right)^2, \qquad s = \sqrt{s^2} .
```
Varianța este (aproape) media pătratelor abaterilor față de medie; deviația standard se măsoară în aceleași unități ca datele. Împărțim la ``n - 1`` și nu la ``n`` pentru că abaterile sînt calculate față de ``\overline{x}``, care a fost estimată din aceleași date: cu ``n - 1`` estimarea varianței populației nu este, în medie, prea mică.
* **Cuartilele:** ``Q_1`` (un sfert din date sînt sub ea), ``Q_2`` (mediana) și ``Q_3`` (trei sferturi din date sînt sub ea). **Abaterea intercuartilică** ``IQR = Q_3 - Q_1`` este lățimea intervalului care conține jumătatea din mijloc a datelor.
* **Valori aberante** (*outliers*): prin convenție, valorile mai mici decît ``Q_1 - 1.5\,IQR`` sau mai mari decît ``Q_3 + 1.5\,IQR``.

Mediana și ``IQR`` sînt **robuste**: o singură valoare extremă abia le modifică. Media și deviația standard sînt sensibile la valorile extreme.

### 1.3. Exemplu: paraziți pe libelule
Numărul de paraziți găsiți pe ``20`` de libelule este o variabilă numerică discretă:
"""

# ╔═╡ a1b2c3d4-0004-4a00-8000-000000000004
let
	x = parazitii
	(media = mean(x), mediana = median(x), modul = mode(x), varianta = round(var(x), digits = 1),
		deviatia_standard = round(std(x), digits = 2), Q1 = quantile(x, 0.25),
		Q3 = quantile(x, 0.75), IQR = iqr(x), amplitudinea = maximum(x) - minimum(x))
end

# ╔═╡ a1b2c3d4-0005-4a00-8000-000000000005
md"""
**Interpretare.**
* Media (``27.45``) este puțin mai mare decît mediana (``25.5``): distribuția are o „coadă” spre dreapta (**asimetrie pozitivă**), dată de cîteva libelule cu mulți paraziți. Modul (``5``) spune puțin despre date atît de împrăștiate.
* ``Q_3 + 1.5\,IQR = 42.25 + 48 = 90.25``, iar ``Q_1 - 1.5\,IQR < 0``: nu există valori aberante.
* Varianța (``\approx 420``) este de ``15`` ori mai mare decît media. La paraziți acesta este un tipar obișnuit: cele mai multe gazde au puțini paraziți, iar cîteva gazde poartă o mare parte din ei (paraziții sînt **agregați**). În Cursul 12 vom vedea că pentru paraziți distribuiți complet la întîmplare (distribuția Poisson) varianța ar fi egală cu media.
* *Notă:* există mai multe convenții pentru cuartile. Calculate de mînă, ca mediane ale celor două jumătăți ale datelor ordonate, obținem ``Q_1 = 8.5`` și ``Q_3 = 42.5``; Julia folosește o interpolare și obține ``10.25`` și ``42.25``. Diferențele contează puțin pentru eșantioane mari.

### 🎛️ Experimentați
**Robustețe.** Adăugați o a ``21``-a libelulă cu un număr mare de paraziți și urmăriți media (roșu) și mediana (albastru). Dedesubt, **diagrama cu mustăți** (*boxplot*): cutia merge de la ``Q_1`` la ``Q_3``, linia din cutie este mediana, mustățile ajung pînă la cele mai depărtate valori care nu sînt aberante, iar valorile aberante apar ca puncte.

Adaugă libelula: $(@bind adauga_lib PlutoUI.CheckBox(default=false)) ``\quad`` cu numărul de paraziți: $(@bind extra_lib PlutoUI.Slider(0:10:300, show_value=true, default=200))

Numărul de clase ale histogramei: $(@bind clase_lib PlutoUI.Slider(3:1:15, show_value=true, default=7))
"""

# ╔═╡ a1b2c3d4-0006-4a00-8000-000000000006
let
	x = adauga_lib ? [parazitii; extra_lib] : parazitii
	m, md_ = mean(x), median(x)
	sus = maximum(x) + 10

	fig = Figure(size = (1000, 560))
	ax1 = Axis(fig[1, 1], title = "Paraziți pe $(length(x)) libelule",
		subtitle = @sprintf("media = %.2f,  mediana = %.1f,  s = %.2f,  IQR = %.2f", m, md_, std(x), iqr(x)),
		xlabel = "Numărul de paraziți", ylabel = "Numărul de libelule", limits = (-5, max(sus, 80), 0, nothing))
	hist!(ax1, x, bins = range(minimum(x), maximum(x), length = clase_lib + 1),
		color = (:seagreen, 0.6), strokecolor = :black, strokewidth = 1)
	vlines!(ax1, m, color = :crimson, linewidth = 3, label = "media")
	vlines!(ax1, md_, color = :royalblue, linewidth = 3, linestyle = :dash, label = "mediana")
	axislegend(ax1, position = :rt)

	ax2 = Axis(fig[2, 1], xlabel = "Numărul de paraziți", limits = (-5, max(sus, 80), 0.4, 1.6),
		yticksvisible = false, yticklabelsvisible = false)
	boxplot!(ax2, fill(1, length(x)), x, orientation = :horizontal, color = (:seagreen, 0.6),
		strokecolor = :black, strokewidth = 1, whiskerwidth = 0.5, show_outliers = true)
	linkxaxes!(ax1, ax2)
	rowsize!(fig.layout, 2, Relative(0.22))
	fig
end

# ╔═╡ 22e95842-e21c-4b96-b53c-00e16f885aff
md"""
### 🤔 Ce am observat?
* O singură libelulă cu ``200`` de paraziți mută media de la ``27.45`` la aproximativ ``36``, dar mediana doar de la ``25.5`` la ``27``. Deviația standard se dublează (de la ``20.5`` la ``42.6``), în timp ce ``IQR`` se schimbă puțin. În diagrama cu mustăți libelula nouă apare ca valoare aberantă.
* De aceea, pentru date asimetrice sau cu valori extreme (venituri, abundențe, încărcături parazitare) se raportează de obicei mediana și cuartilele, nu media și deviația standard.
* Forma histogramei depinde de numărul de clase: cu prea puține clase pierdem detaliile, cu prea multe vedem doar zgomot.

### ✅ Verificare rapidă
Cinci cuiburi au ``3, 4, 4, 5, 9`` ouă. Calculați de mînă media, mediana, modul, varianța și deviația standard.
"""

# ╔═╡ 8795ad32-90da-4c07-bdbf-aa28da136ad4
hint(md"Media: ``25/5 = 5``. Mediana: ``4`` (a treia valoare). Modul: ``4``. Abaterile față de medie sînt ``-2, -1, -1, 0, 4``, cu pătratele ``4, 1, 1, 0, 16``, a căror sumă este ``22``; ``s^2 = 22/4 = 5.5`` și ``s \approx 2.35``. Cuibul cu ``9`` ouă trage media peste mediană.")

# ╔═╡ a1b2c3d4-0007-4a00-8000-000000000007
md"""
### 1.4. Date categoriale
O variabilă categorială se rezumă prin **frecvențele** categoriilor (absolute: numărul de indivizi; relative: proporția lor) și se reprezintă prin **diagrame cu bare** sau **diagrame circulare**. Exemplu: decesele din epidemia de SARS din 2002–2003, în cele cinci țări și teritorii cu cele mai multe decese (date OMS).
"""

# ╔═╡ a1b2c3d4-0008-4a00-8000-000000000008
let
	tari = ["China", "Hong Kong", "Canada", "Taiwan", "Singapore"]
	decese = [349, 299, 43, 37, 33]
	culori = Makie.wong_colors()[1:5]
	frecv = decese ./ sum(decese)

	fig = Figure(size = (1100, 430))
	ax1 = Axis(fig[1, 1], title = "Decese SARS (2002–2003): diagramă cu bare",
		ylabel = "Numărul de decese", xticks = (1:5, tari))
	barplot!(ax1, 1:5, decese, color = culori, strokecolor = :black, strokewidth = 1,
		bar_labels = [@sprintf("%d (%.0f%%)", d, 100f) for (d, f) in zip(decese, frecv)])
	ylims!(ax1, 0, 400)

	ax2 = Axis(fig[1, 2], title = "Aceleași date: diagramă circulară", aspect = DataAspect())
	pie!(ax2, decese, color = culori, strokecolor = :white, strokewidth = 2)
	hidedecorations!(ax2); hidespines!(ax2)
	Legend(fig[1, 3], [PolyElement(color = c) for c in culori], tari)
	fig
end

# ╔═╡ 95c5f8cb-99fe-41ea-975d-ff427eb1a6d5
md"""
**Ce observăm:** pe diagrama circulară este greu de spus dacă Canada a avut mai multe decese decît Taiwanul; pe diagrama cu bare se vede imediat. Ochiul compară mai bine lungimi decît unghiuri sau arii, de aceea diagramele cu bare sînt de obicei preferabile.
"""

# ╔═╡ a1b2c3d4-0010-4a00-8000-000000000010
md"""
## 🔗 2. Relații între variabile
Dacă măsurăm **două** variabile pe aceiași indivizi, ne întrebăm dacă ele sînt legate: se schimbă una odată cu cealaltă?

### 2.1. Două variabile categoriale: tabelul de contingență
Pentru a testa antiviralul rimantadină împotriva gripei, ``76`` de copii au fost împărțiți în două grupuri: unii au primit medicamentul, ceilalți un **placebo** (o pastilă fără substanță activă). Rezultatele se rezumă într-un **tabel de contingență**:

| | Infectați | Neinfectați | Total |
| :--- | :---: | :---: | :---: |
| **Placebo** | ``20`` | ``21`` | ``41`` |
| **Rimantadină** | ``1`` | ``34`` | ``35`` |
| **Total** | ``21`` | ``55`` | ``76`` |

Grupurile au mărimi diferite, deci comparăm **proporțiile** pe fiecare linie: în grupul placebo s-au infectat ``20/41 \approx 49\%`` dintre copii, în grupul tratat ``1/35 \approx 2.9\%``. Raportul lor, **riscul relativ**, este ``0.49 / 0.029 \approx 17``: un copil netratat s-a infectat de aproximativ ``17`` ori mai des. Aceste proporții pe linii sînt **probabilități condiționate** (secțiunea 4.2).
"""

# ╔═╡ a1b2c3d4-0010-4a00-8000-000000000012
let
	grupuri = ["Placebo", "Rimantadină"]
	infectati, total = [20, 1], [41, 35]
	p = infectati ./ total

	fig = Figure(size = (800, 380))
	ax = Axis(fig[1, 1], title = "Proporția copiilor infectați, pe grupuri",
		xlabel = "Proporție", yticks = (1:2, grupuri), limits = (0, 1, 0.4, 2.6))
	barplot!(ax, 1:2, ones(2), direction = :x, color = (:seagreen, 0.5), label = "neinfectați")
	barplot!(ax, 1:2, p, direction = :x, color = :crimson, label = "infectați",
		bar_labels = [@sprintf("%.1f%%", 100q) for q in p], label_color = :black)
	Legend(fig[2, 1], ax, orientation = :horizontal, framevisible = false)
	fig
end

# ╔═╡ a1b2c3d4-0010-4a00-8000-000000000013
md"""
### 2.2. Două variabile numerice: corelație și regresie
Într-un studiu din Marea Britanie, pentru ``25`` de grupuri ocupaționale (mineri, fermieri, funcționari etc.) s-au calculat un **indice al consumului de țigări** și un **indice al mortalității prin cancer pulmonar**; valoarea ``100`` înseamnă media întregii populații. Fiecare grup este un punct în **diagrama de împrăștiere** (*scatter plot*).

**Coeficientul de corelație** (Pearson) măsoară cît de bine se așază punctele pe o dreaptă:
```math
r = \frac{\sum_i (x_i - \overline{x})(y_i - \overline{y})}{\sqrt{\sum_i (x_i - \overline{x})^2}\ \sqrt{\sum_i (y_i - \overline{y})^2}}, \qquad -1 \le r \le 1 .
```
Pentru ``r`` aproape de ``1`` punctele sînt aproape pe o dreaptă crescătoare, pentru ``r`` aproape de ``-1`` pe una descrescătoare, iar ``r \approx 0`` înseamnă lipsa unei tendințe **liniare**.

**Dreapta de regresie** ``y = a\,x + b`` este dreapta pentru care suma pătratelor abaterilor verticale (**reziduurile** ``y_i - (a\,x_i + b)``)
```math
S(a, b) = \sum_{i=1}^n \big(y_i - a\,x_i - b\big)^2
```
este minimă (**metoda celor mai mici pătrate**, Legendre și Gauss, începutul secolului al XIX-lea). Ca în Cursul 2, la minim derivata se anulează: derivînd după ``b``, ``-2\sum_i (y_i - a\,x_i - b) = 0``, adică ``b = \overline{y} - a\,\overline{x}``: dreapta trece prin punctul mediu ``(\overline{x}, \overline{y})``. Derivînd și după ``a`` se obține
```math
a = \frac{\sum_i (x_i - \overline{x})(y_i - \overline{y})}{\sum_i (x_i - \overline{x})^2} .
```

### 🎛️ Experimentați
Căutați singuri dreapta potrivită: modificați panta ``a`` și ordonata la origine ``b``. Segmentele verticale sînt reziduurile; în dreapta, pătratele lor. Comparați ``S(a, b)`` cu minimul.

Panta ``a``: $(@bind a_reg PlutoUI.Slider(0.0:0.05:2.0, show_value=true, default=0.5)) ``\quad`` Ordonata ``b``: $(@bind b_reg PlutoUI.Slider(-80:5:80, show_value=true, default=55))

Arată dreapta celor mai mici pătrate: $(@bind arata_reg PlutoUI.CheckBox(default=false))
"""

# ╔═╡ a1b2c3d4-0011-4a00-8000-000000000014
let
	x, y = fumat, mortalitate
	a0, b0 = regresie(x, y)
	r = cor(x, y)
	S(a, b) = sum((y .- a .* x .- b) .^ 2)
	rez = y .- a_reg .* x .- b_reg

	fig = Figure(size = (1200, 500))
	ax1 = Axis(fig[1, 1], title = "Fumat și cancer pulmonar (25 de grupuri ocupaționale)",
		subtitle = @sprintf("r = %.3f,  r² = %.3f", r, r^2),
		xlabel = "Indicele consumului de țigări", ylabel = "Indicele mortalității",
		limits = (60, 145, 40, 165))
	for i in eachindex(x)
		lines!(ax1, [x[i], x[i]], [y[i], a_reg * x[i] + b_reg], color = (:gray40, 0.7))
	end
	xs = [60, 145]
	lines!(ax1, xs, a_reg .* xs .+ b_reg, color = :darkorange, linewidth = 3,
		label = @sprintf("y = %.2f x %s %.0f", a_reg, b_reg < 0 ? "−" : "+", abs(b_reg)))
	if arata_reg
		lines!(ax1, xs, a0 .* xs .+ b0, color = :royalblue, linewidth = 3, linestyle = :dash,
			label = @sprintf("cele mai mici pătrate: y = %.2f x %s %.1f", a0, b0 < 0 ? "−" : "+", abs(b0)))
		scatter!(ax1, [mean(x)], [mean(y)], color = :royalblue, marker = :xcross, markersize = 18)
	end
	scatter!(ax1, x, y, color = :crimson, markersize = 10)
	axislegend(ax1, position = :lt, backgroundcolor = (:white, 0.85))

	ax2 = Axis(fig[1, 2], title = "Pătratele reziduurilor",
		subtitle = @sprintf("S(a, b) = %.0f;  minimul S = %.0f", S(a_reg, b_reg), S(a0, b0)),
		xlabel = "Grupul ocupațional", ylabel = "(yᵢ − a xᵢ − b)²")
	barplot!(ax2, 1:length(x), rez .^ 2, color = (:darkorange, 0.7))
	colsize!(fig.layout, 2, Relative(0.35))
	fig
end

# ╔═╡ 691db749-1a5a-4e31-baec-97634f09aa4e
md"""
### 🤔 Ce am observat?
* Minimul lui ``S`` se atinge pentru ``a \approx 1.09`` și ``b \approx -2.9``: o creștere cu ``10`` puncte a indicelui de fumat corespunde, în medie, unei creșteri cu aproximativ ``11`` puncte a indicelui de mortalitate.
* ``r \approx 0.72`` arată o corelație pozitivă destul de puternică. ``r^2 \approx 0.51`` este proporția din variabilitatea mortalității „explicată” de dreapta de regresie; restul se datorează altor factori.
* **Corelația nu înseamnă cauzalitate.** Grupurile ocupaționale diferă și prin alte expuneri (praf, azbest, poluare, venituri), care pot fi legate și de fumat, și de cancer (**factori de confuzie**). Că fumatul cauzează cancer pulmonar s-a stabilit prin multe alte studii, nu dintr-o singură corelație.
* Datele sînt **medii pe grupuri**, nu valori individuale: o corelație între grupuri nu se transferă automat la indivizi.

### ✅ Verificare rapidă
Folosind dreapta de regresie ``y \approx 1.09\,x - 2.9``, ce indice de mortalitate prezicem pentru un grup cu indicele de fumat ``120``? Este rezonabil să folosim aceeași dreaptă pentru un indice de fumat de ``300``?
"""

# ╔═╡ c78b04a9-ac8b-42f4-b82d-d413a3c5ebbd
hint(md"``1.09 \cdot 120 - 2.9 \approx 128``. Pentru ``x = 300`` dreapta ar prezice ``\approx 324``, dar datele merg doar pînă la ``x \approx 137``: nu știm dacă relația rămîne liniară în afara intervalului observat. Predicția în afara datelor (**extrapolarea**) este riscantă, ca și folosirea unei tangente departe de punctul de contact (Cursul 2).")

# ╔═╡ a1b2c3d4-0012-4a00-8000-000000000015
md"""
## 🔢 3. Numărare
Pentru a calcula probabilități trebuie adesea să **numărăm** rezultatele posibile.

* **Regula produsului:** dacă o alegere se face în ``k`` etape, cu ``n_1, n_2, \dots, n_k`` variante la fiecare etapă, numărul total de variante este ``n_1 \cdot n_2 \cdots n_k``. *Exemplu:* un codon este o secvență de ``3`` baze din ``\{A, C, G, T\}``, deci există ``4 \cdot 4 \cdot 4 = 64`` de codoni, suficienți pentru a codifica cei ``20`` de aminoacizi.
* **Permutări:** numărul de moduri în care putem **ordona** ``n`` obiecte distincte este ``P_n = n! = 1 \cdot 2 \cdots n``.
* **Aranjamente:** numărul de moduri de a alege ``k`` obiecte din ``n``, **contînd ordinea**, este
```math
A_n^k = n\,(n - 1)\cdots(n - k + 1) = \frac{n!}{(n - k)!} .
```
* **Combinări:** numărul de moduri de a alege ``k`` obiecte din ``n``, **fără ordine** (submulțimi cu ``k`` elemente), este
```math
C_n^k = \binom{n}{k} = \frac{A_n^k}{k!} = \frac{n!}{k!\,(n - k)!} .
```
Fiecare submulțime cu ``k`` elemente poate fi ordonată în ``k!`` moduri, de aici împărțirea la ``k!``.

*Exemplu:* după infectarea cu HIV, în organism apar numeroase variante genetice ale virusului, dar la transmitere trec doar cîteva. Dacă o persoană poartă ``150`` de variante și transmite ``10`` dintre ele, numărul de combinații posibile este ``\binom{150}{10}``:
"""

# ╔═╡ a1b2c3d4-0012-4a00-8000-000000000016
binomial(big(150), 10)

# ╔═╡ 2ee90f7f-16ae-48bb-9659-0eb843bda4d6
md"""
adică aproximativ ``1.2 \cdot 10^{15}``. (Am folosit `big` pentru că rezultatul depășește numerele întregi obișnuite pentru ``n`` mai mare.)

### ✅ Verificare rapidă
1. Un locus are ``3`` alele, ``A``, ``B`` și ``O`` (grupele de sînge). Cîte genotipuri diferite există? Dar pentru ``m`` alele?
2. În cîte moduri putem alege ``3`` parcele de studiu din ``10``? Dar dacă cele ``3`` parcele primesc tratamente diferite (``T_1``, ``T_2``, ``T_3``)?
"""

# ╔═╡ 7bfd3642-657a-4de9-9776-a46ed7853dc0
hint(md"1. Un genotip este o pereche neordonată de alele: ``3`` homozigoți (``AA``, ``BB``, ``OO``) și ``\binom32 = 3`` heterozigoți (``AB``, ``AO``, ``BO``), în total ``6``. Pentru ``m`` alele: ``m + \binom{m}{2} = \frac{m(m + 1)}{2}``. (Fenotipurile sînt doar ``4``, A, B, AB și O, pentru că ``A`` și ``B`` sînt dominante față de ``O``.) 2. ``\binom{10}{3} = 120`` de alegeri fără ordine; cu tratamente diferite contează ordinea: ``A_{10}^3 = 10 \cdot 9 \cdot 8 = 720``.")

# ╔═╡ a1b2c3d4-0012-4a00-8000-000000000017
md"""
## 🎲 4. Probabilități

### 4.1. Experimente aleatoare și probabilitate
Un **experiment aleator** are mai multe rezultate posibile, pe care nu le putem prezice cu certitudine: genotipul unui descendent, sexul unui pui, dacă o sămînță germinează. Mulțimea rezultatelor posibile este **spațiul de selecție** ``\Omega``; submulțimile lui ``\Omega`` sînt **evenimente**. O **probabilitate** asociază fiecărui eveniment ``E`` un număr ``P(E)`` astfel încît
* ``0 \le P(E) \le 1`` și ``P(\Omega) = 1``;
* dacă ``E`` și ``F`` nu se pot produce simultan (``E \cap F = \emptyset``), atunci ``P(E \cup F) = P(E) + P(F)``.

De aici rezultă, de exemplu, ``P(\text{non } E) = 1 - P(E)``. Dacă toate cele ``N`` rezultate sînt **egal probabile**, atunci ``P(E) = \dfrac{\text{numărul de rezultate favorabile}}{N}``.

*Exemplu (Mendel).* Încrucișăm doi părinți heterozigoți ``Aa \times Aa``. Fiecare părinte transmite ``A`` sau ``a`` cu probabilitatea ``\frac12``, deci ``\Omega = \{AA, Aa, aA, aa\}`` (prima literă vine de la mamă), cu rezultate egal probabile:
```math
P(AA) = \frac14, \qquad P(\text{heterozigot}) = P(\{Aa, aA\}) = \frac12, \qquad P(aa) = \frac14 .
```
**Interpretarea frecvențială:** dacă repetăm experimentul de multe ori, **frecvența relativă** a unui eveniment (proporția repetițiilor în care se produce) se apropie de probabilitatea lui.

### 🎛️ Experimentați
Simulăm ``N`` descendenți ai încrucișării ``Aa \times Aa``. În stînga, frecvența relativă a genotipului ``aa`` după primii ``n`` descendenți; în dreapta, frecvențele celor trei genotipuri.

Numărul de descendenți ``N``: $(@bind N_mendel PlutoUI.Slider([10, 50, 100, 500, 1000, 5000], show_value=true, default=100)) ``\quad`` $(@bind resim_mendel PlutoUI.Button("Simulează din nou"))
"""

# ╔═╡ 3a344f36-fab7-4e87-97f4-96ab337f2931
let
	resim_mendel
	N = N_mendel
	# fiecare părinte transmite a cu probabilitatea 1/2
	de_la_mama = rand(Bool, N)
	de_la_tata = rand(Bool, N)
	nr_a = de_la_mama .+ de_la_tata                  # 0 = AA, 1 = heterozigot, 2 = aa
	frecv_aa = cumsum(nr_a .== 2) ./ (1:N)
	f = [count(==(k), nr_a) / N for k in 0:2]

	fig = Figure(size = (1150, 430))
	ax1 = Axis(fig[1, 1], title = "Frecvența relativă a genotipului aa",
		subtitle = @sprintf("după %d descendenți: %.3f (probabilitatea: 0.25)", N, frecv_aa[end]),
		xlabel = "Numărul de descendenți n (scară logaritmică)", ylabel = "Frecvența relativă",
		xscale = log10, xticks = filter(<=(N), [1, 10, 100, 1000, 5000]), limits = (1, N, 0, 1))
	hlines!(ax1, 0.25, color = :black, linestyle = :dash, linewidth = 2)
	lines!(ax1, 1:N, frecv_aa, color = :crimson, linewidth = 2.5)

	ax2 = Axis(fig[1, 2], title = "Frecvențele genotipurilor", xticks = (1:3, ["AA", "Aa", "aa"]),
		ylabel = "Frecvența relativă", limits = (0.4, 3.6, 0, 0.75))
	barplot!(ax2, 1:3, f, color = (:seagreen, 0.6), strokecolor = :black, strokewidth = 1,
		bar_labels = [@sprintf("%.3f", q) for q in f])
	linesegments!(ax2, [Point2f(k + d, q) for (k, q) in zip(1:3, [0.25, 0.5, 0.25]) for d in (-0.4, 0.4)],
		color = :black, linewidth = 3, linestyle = :dash, label = "probabilitățile 1/4, 1/2, 1/4")
	axislegend(ax2, position = :lt)
	colsize!(fig.layout, 2, Relative(0.4))
	fig
end

# ╔═╡ 9a61771b-3c52-4c81-a5c9-f3d5b9b6c849
md"""
### 🤔 Ce am observat?
* Pentru ``N`` mic frecvențele diferă mult de la o simulare la alta: din ``10`` descendenți pot fi ``0``, ``2`` sau ``5`` de tip ``aa``. Mendel a putut formula legile eredității pentru că a numărat mii de plante.
* Cînd ``n`` crește, frecvența relativă a lui ``aa`` se stabilizează în jurul lui ``0.25``, iar abaterile scad aproximativ ca ``1/\sqrt{n}``: de ``100`` de ori mai multe date dau o precizie de ``10`` ori mai bună. Acest fenomen, **legea numerelor mari**, va fi enunțat precis în Cursul 13.

### 4.2. Probabilitate condiționată
Dacă știm că s-a produs evenimentul ``F``, spațiul de selecție se restrînge la ``F``. **Probabilitatea lui ``E`` condiționată de ``F``** este
```math
P(E \mid F) = \frac{P(E \cap F)}{P(F)}, \qquad P(F) > 0 .
```
*Exemplul 1 (boala Huntington).* Boala este cauzată de o alelă **dominantă** ``A``: indivizii ``AA`` și ``Aa`` sînt bolnavi, ``aa`` sînt sănătoși. Un copil al părinților ``Aa \times Aa`` este bolnav. Care este probabilitatea ca el să fie homozigot ``AA``? Știind că este bolnav, spațiul se restrînge la ``\{AA, Aa, aA\}``, cu rezultate egal probabile:
```math
P(AA \mid \text{bolnav}) = \frac{P(AA)}{P(\text{bolnav})} = \frac{1/4}{3/4} = \frac13 .
```
*Exemplul 2 (fibroza chistică).* Boala este cauzată de o alelă **recesivă** ``a``: doar indivizii ``aa`` sînt bolnavi. Un copil sănătos al doi părinți purtători (``Aa \times Aa``) este purtător (``Aa`` sau ``aA``) cu probabilitatea ``\frac{1/2}{3/4} = \frac23``, nu ``\frac12``.

*Exemplul 3.* Proporțiile din tabelul de contingență din secțiunea 2.1 sînt probabilități condiționate: ``P(\text{infectat} \mid \text{placebo}) \approx 20/41``.

### 4.3. Independență și formula probabilității totale
Din definiție obținem **regula înmulțirii**: ``P(E \cap F) = P(E \mid F)\,P(F)``. Evenimentele ``E`` și ``F`` sînt **independente** dacă informația că ``F`` s-a produs nu schimbă probabilitatea lui ``E``, adică ``P(E \mid F) = P(E)``, sau, echivalent,
```math
P(E \cap F) = P(E)\,P(F) .
```
*Exemplu:* alela transmisă de mamă și cea transmisă de tată sînt independente, deci ``P(aa) = \frac12 \cdot \frac12 = \frac14``.

Dacă evenimentele ``F_1, F_2, \dots, F_k`` nu se pot produce simultan și unul dintre ele se produce sigur (o **partiție** a lui ``\Omega``), atunci are loc **formula probabilității totale**:
```math
P(E) = P(E \mid F_1)\,P(F_1) + P(E \mid F_2)\,P(F_2) + \dots + P(E \mid F_k)\,P(F_k) .
```
*Exemplu:* un bărbat bolnav de Huntington are o femeie sănătoasă (``aa``). Să presupunem că el este ``AA`` cu probabilitatea ``0.05`` și ``Aa`` cu probabilitatea ``0.95``. Dacă este ``AA``, copilul primește sigur ``A`` și este bolnav; dacă este ``Aa``, copilul este bolnav cu probabilitatea ``\frac12``. Deci
```math
P(\text{copil bolnav}) = 1 \cdot 0.05 + \frac12 \cdot 0.95 = 0.525 .
```

### 4.4. Formula lui Bayes: testele de diagnostic
Adesea cunoaștem ``P(E \mid F)``, dar ne interesează ``P(F \mid E)``. Din regula înmulțirii, ``P(F \mid E)\,P(E) = P(E \cap F) = P(E \mid F)\,P(F)``, deci
```math
P(F \mid E) = \frac{P(E \mid F)\,P(F)}{P(E)} \qquad \text{(formula lui Bayes, T. Bayes, 1763)},
```
unde ``P(E)`` se calculează cu formula probabilității totale.

Un **test de diagnostic** (pentru o boală la oameni sau la animale, pentru prezența unei specii prin ADN din mediu etc.) este caracterizat prin:
* **prevalența** ``p = P(B)``: proporția bolnavilor în populația testată;
* **sensibilitatea** ``P(+ \mid B)``: proporția bolnavilor depistați de test;
* **specificitatea** ``P(- \mid S)``: proporția sănătoșilor la care testul este negativ.

Persoana testată vrea să știe altceva: dacă testul este pozitiv, care este probabilitatea să fie bolnavă? Cu formula lui Bayes,
```math
P(B \mid +) = \frac{P(+ \mid B)\,p}{P(+ \mid B)\,p + \big(1 - P(- \mid S)\big)(1 - p)} .
```

### 🎛️ Experimentați
În stînga, ``1000`` de indivizi testați: fiecare pătrățel este un individ. În dreapta, ``P(B \mid +)`` în funcție de prevalență.

Prevalența ``p``: $(@bind prev_b PlutoUI.Slider([0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5], show_value=true, default=0.01))

Sensibilitatea: $(@bind sens_b PlutoUI.Slider(0.80:0.01:1.0, show_value=true, default=0.99)) ``\quad`` Specificitatea: $(@bind spec_b PlutoUI.Slider(0.80:0.01:1.0, show_value=true, default=0.95))
"""

# ╔═╡ f7bdd40b-3cbb-4227-b3db-86d4484a3de0
let
	vpp(p) = sens_b * p / (sens_b * p + (1 - spec_b) * (1 - p))   # P(B | +)
	N = 1000
	bolnavi = round(Int, N * prev_b)
	VP = round(Int, bolnavi * sens_b)                    # bolnavi cu test pozitiv
	FN = bolnavi - VP                                     # bolnavi cu test negativ
	FP = round(Int, (N - bolnavi) * (1 - spec_b))         # sănătoși cu test pozitiv
	AN = N - bolnavi - FP                                 # sănătoși cu test negativ
	categorii = [fill(1, VP); fill(2, FN); fill(3, FP); fill(4, AN)]
	culori = [:crimson, :orange, :royalblue, :gray85]
	nume = ["bolnavi, test +", "bolnavi, test −", "sănătoși, test +", "sănătoși, test −"]
	coloane = 50
	xs = [(k - 1) % coloane for k in 1:N]
	ys = [-((k - 1) ÷ coloane) for k in 1:N]

	fig = Figure(size = (1250, 470))
	ax1 = Axis(fig[1, 1], title = "1000 de indivizi testați",
		subtitle = "test pozitiv: $(VP + FP), dintre care bolnavi: $(VP)", aspect = DataAspect())
	scatter!(ax1, xs, ys, color = culori[categorii], marker = :rect, markersize = 11)
	hidedecorations!(ax1); hidespines!(ax1)
	Legend(fig[2, 1], [MarkerElement(color = c, marker = :rect, markersize = 15) for c in culori],
		["$(n) ($(m))" for (n, m) in zip(nume, (VP, FN, FP, AN))], orientation = :horizontal,
		nbanks = 2, framevisible = false)

	ax2 = Axis(fig[1, 2], title = "Probabilitatea de a fi bolnav dacă testul este pozitiv",
		subtitle = @sprintf("p = %.3f:  P(B | +) = %.3f", prev_b, vpp(prev_b)),
		xlabel = "Prevalența p (scară logaritmică)", ylabel = "P(B | +)", xscale = log10,
		limits = (1e-3, 1, 0, 1))
	ps = 10 .^ range(-3, 0, length = 300)
	lines!(ax2, ps, vpp.(ps), color = :crimson, linewidth = 3)
	scatter!(ax2, [prev_b], [vpp(prev_b)], color = :crimson, markersize = 16, strokewidth = 1.5)
	colsize!(fig.layout, 1, Relative(0.55))
	fig
end

# ╔═╡ 2be25b7a-559b-41fb-803d-506827ecc3f8
md"""
### 🤔 Ce am observat?
* Cu prevalența ``1\%``, un test cu sensibilitatea ``99\%`` și specificitatea ``95\%`` pare excelent, dar dintre cei aproximativ ``60`` de pozitivi doar ``10`` sînt bolnavi: ``P(B \mid +) \approx 0.17``. Cei ``5\%`` de rezultate fals pozitive dintr-un număr mare de sănătoși sînt mult mai mulți decît bolnavii.
* Cu cît boala este mai rară, cu atît un rezultat pozitiv este mai puțin convingător. De aceea, testele de depistare în masă a bolilor rare sînt urmate de un al doilea test, de confirmare (Exercițiul 3).
* Specificitatea contează mai mult decît sensibilitatea cînd prevalența este mică: mutați glisorul specificității la ``0.99`` și apoi la ``1``.

### ✅ Verificare rapidă
Calculați ``P(B \mid +)`` cu formula lui Bayes pentru prevalența ``1\%``, sensibilitatea ``99\%`` și specificitatea ``95\%``. Calculați și ``P(S \mid -)``, probabilitatea de a fi sănătos dacă testul este negativ.
"""

# ╔═╡ 8cfefe2b-04be-4d13-9207-724fc84c210b
hint(md"``P(+) = 0.99 \cdot 0.01 + 0.05 \cdot 0.99 = 0.0099 + 0.0495 = 0.0594``, deci ``P(B \mid +) = 0.0099 / 0.0594 \approx 0.167``. ``P(-) = 0.01 \cdot 0.01 + 0.95 \cdot 0.99 = 0.0001 + 0.9405 = 0.9406``, deci ``P(S \mid -) = 0.9405 / 0.9406 \approx 0.9999``: un rezultat negativ este foarte sigur, unul pozitiv nu.")

# ╔═╡ a1b2c3d4-0013-4a00-8000-000000000019
md"""
## 📦 5. Variabile aleatoare: distribuțiile binomială și normală
O **variabilă aleatoare** ``X`` asociază un număr fiecărui rezultat al unui experiment aleator: numărul de copii bolnavi dintr-o familie, numărul de semințe care germinează, masa unui pui. **Distribuția** lui ``X`` spune ce valori ia ``X`` și cu ce probabilități. Pentru o variabilă discretă, **media** (valoarea așteptată) este media valorilor ponderată cu probabilitățile:
```math
E[X] = \sum_k k\,P(X = k) .
```
Definițiile precise, pentru variabile discrete și continue, sînt subiectul Cursului 12.

### 5.1. Distribuția binomială
Repetăm de ``n`` ori, **independent**, un experiment cu două rezultate, „succes” (cu probabilitatea ``p``) și „eșec” (cu probabilitatea ``1 - p``). Fie ``X`` numărul de succese. O secvență anume cu ``k`` succese și ``n - k`` eșecuri (de exemplu ``SSE\dots``) are, prin independență, probabilitatea ``p^k(1 - p)^{n - k}``, iar pozițiile celor ``k`` succese se pot alege în ``\binom{n}{k}`` moduri (secțiunea 3). Deci
```math
P(X = k) = \binom{n}{k}\,p^k\,(1 - p)^{n - k}, \qquad k = 0, 1, \dots, n .
```
Spunem că ``X`` are **distribuția binomială** ``\mathrm{Bin}(n, p)``. Media ei este ``E[X] = n\,p``, iar varianța ``n\,p\,(1 - p)``.

*Exemple:*
* Doi părinți purtători ai fibrozei chistice au ``n = 4`` copii; fiecare este bolnav cu probabilitatea ``p = \frac14``, independent de ceilalți. Probabilitatea ca exact un copil să fie bolnav este ``\binom41\,\frac14\left(\frac34\right)^3 = \frac{27}{64} \approx 0.42``.
* Semănăm ``n = 20`` de semințe, fiecare germinînd cu probabilitatea ``p = 0.7``: numărul de semințe germinate este ``\mathrm{Bin}(20, 0.7)``, cu media ``14``.

### 🎛️ Experimentați
Barele arată probabilitățile ``P(X = k)``. Punctele negre sînt frecvențele relative obținute repetînd experimentul de ``R`` ori (de exemplu, ``R`` loturi de cîte ``n`` semințe).

Numărul de încercări ``n``: $(@bind n_bin PlutoUI.Slider(1:1:60, show_value=true, default=20)) ``\quad`` Probabilitatea de succes ``p``: $(@bind p_bin PlutoUI.Slider(0.05:0.05:0.95, show_value=true, default=0.7))

Numărul de repetiții ``R``: $(@bind R_bin PlutoUI.Slider([20, 100, 1000, 10000], show_value=true, default=100))
"""

# ╔═╡ a1b2c3d4-0016-4a00-8000-000000000023
let
	d = Binomial(n_bin, p_bin)
	k = 0:n_bin
	sim = rand(d, R_bin)
	frecv = [count(==(j), sim) / R_bin for j in k]

	fig = Figure(size = (950, 460))
	ax = Axis(fig[1, 1], title = "Distribuția binomială Bin($n_bin, $p_bin)",
		subtitle = @sprintf("media n p = %.1f,  deviația standard √(n p (1 − p)) = %.2f;  media celor %d repetiții: %.2f",
			mean(d), std(d), R_bin, mean(sim)),
		xlabel = "Numărul de succese (k)", ylabel = "P(X = k)", limits = (-1, n_bin + 1, 0, nothing))
	barplot!(ax, k, pdf.(d, k), color = (:teal, 0.6), strokecolor = :black, strokewidth = 1,
		label = "probabilitățile P(X = k)")
	scatter!(ax, k, frecv, color = :black, markersize = 9, label = "frecvențele relative simulate")
	vlines!(ax, mean(d), color = :crimson, linestyle = :dash, linewidth = 2, label = "media n p")
	Legend(fig[2, 1], ax, orientation = :horizontal, framevisible = false)
	fig
end

# ╔═╡ 038f0109-40e1-4615-8e60-ec4b3abc6824
md"""
### 🤔 Ce am observat?
* Valorile cele mai probabile sînt în jurul mediei ``n\,p``. Pentru ``p = 0.5`` distribuția este simetrică; pentru ``p`` aproape de ``0`` sau de ``1`` este asimetrică.
* Cu cît ``R`` este mai mare, cu atît punctele (frecvențele) sînt mai aproape de bare (probabilitățile), ca la simularea lui Mendel.
* Pentru ``n`` mare, oricare ar fi ``p``, barele iau forma unui **clopot**: distribuția normală din secțiunea următoare. Explicația, **teorema limită centrală**, este în Cursul 13.

### ✅ Verificare rapidă
Pentru familia cu ``4`` copii și ``p = \frac14``: care este probabilitatea ca niciun copil să nu fie bolnav? Dar ca cel puțin unul să fie bolnav?
"""

# ╔═╡ 44902784-5456-411d-a347-cd8ab833beae
hint(md"``P(X = 0) = \left(\frac34\right)^4 = \frac{81}{256} \approx 0.32``. „Cel puțin unul” este contrarul lui „niciunul”: ``P(X \ge 1) = 1 - 0.32 \approx 0.68``. Este mai simplu decît să adunăm ``P(X = 1) + \dots + P(X = 4)``.")

# ╔═╡ a1b2c3d4-0020-4a00-8000-000000000027
md"""
### 5.2. Distribuția normală
O variabilă **continuă** (o masă, o lungime, o concentrație) poate lua orice valoare dintr-un interval, iar probabilitatea unei valori **exacte** este ``0``. Ne interesează probabilitatea ca ``X`` să cadă într-un **interval**, iar aceasta se calculează ca **aria** de sub graficul unei funcții ``f \ge 0``, numită **densitate de probabilitate** (Cursul 3):
```math
P(a \le X \le b) = \int_a^b f(x)\,dx, \qquad \int_{-\infty}^{\infty} f(x)\,dx = 1 .
```
Histograma unui eșantion foarte mare, cu clase foarte înguste și scalată astfel încît aria totală să fie ``1``, se apropie de graficul densității.

Cea mai importantă densitate este a **distribuției normale** (gaussiene) ``\mathcal{N}(\mu, \sigma)``, cu media ``\mu`` și deviația standard ``\sigma``:
```math
f(x) = \frac{1}{\sigma\sqrt{2\pi}}\,e^{-\frac{(x - \mu)^2}{2\sigma^2}} .
```
Graficul ei este un **clopot** simetric față de ``\mu``, cu punctele de inflexiune în ``\mu \pm \sigma``. Distribuția normală descrie bine mărimile care sînt suma multor efecte mici și independente: trăsăturile poligenice (înălțimea, masa la naștere), erorile de măsurare. Probabilitățile se exprimă cu **scorul** ``z = (x - \mu)/\sigma``, care spune la cîte deviații standard de medie se află ``x``; regula ``68``–``95``–``99.7``:
```math
P(\lvert X - \mu\rvert \le \sigma) \approx 0.68, \qquad P(\lvert X - \mu\rvert \le 2\sigma) \approx 0.95, \qquad P(\lvert X - \mu\rvert \le 3\sigma) \approx 0.997 .
```

### 🎛️ Experimentați
Să presupunem că masa adulților unei specii de păsări cîntătoare are distribuția normală cu media ``\mu`` și deviația standard ``\sigma`` (în grame). Aria colorată este probabilitatea ca o pasăre aleasă la întîmplare să aibă masa între ``a`` și ``b``.

Media ``\mu``: $(@bind μ_norm PlutoUI.Slider(15.0:0.5:25.0, show_value=true, default=20.0)) ``\quad`` Deviația standard ``\sigma``: $(@bind σ_norm PlutoUI.Slider(0.5:0.25:4.0, show_value=true, default=2.0))

Intervalul: ``a = `` $(@bind a_norm PlutoUI.Slider(10.0:0.5:30.0, show_value=true, default=18.0)) ``\quad b = `` $(@bind b_norm PlutoUI.Slider(10.0:0.5:30.0, show_value=true, default=22.0))
"""

# ╔═╡ a1b2c3d4-0023-4a00-8000-000000000030
let
	d = Normal(μ_norm, σ_norm)
	a, b = minmax(a_norm, b_norm)
	P = cdf(d, b) - cdf(d, a)
	xs = range(8, 32, length = 600)
	xi = range(a, b, length = 200)

	fig = Figure(size = (950, 430))
	ax = Axis(fig[1, 1], title = "Distribuția normală N($μ_norm, $σ_norm)",
		subtitle = @sprintf("P(%.1f ≤ X ≤ %.1f) = %.3f;  scorurile z: %.2f și %.2f", a, b, P,
			(a - μ_norm) / σ_norm, (b - μ_norm) / σ_norm),
		xlabel = "Masa (g)", ylabel = "Densitatea f(x)", limits = (8, 32, 0, nothing))
	band!(ax, xi, zero.(xi), pdf.(d, xi), color = (:darkorange, 0.45))
	lines!(ax, xs, pdf.(d, xs), color = :black, linewidth = 3)
	for k in -3:3
		vlines!(ax, μ_norm + k * σ_norm, color = (:gray50, k == 0 ? 0.9 : 0.4),
			linestyle = k == 0 ? :solid : :dash)
	end
	text!(ax, μ_norm, 0, text = "μ", align = (:left, :bottom), offset = (4, 4))
	fig
end

# ╔═╡ 4c13dc05-a6fb-4b26-9b8c-96eced792095
md"""
### 🤔 Ce am observat?
* Modificînd ``\mu`` clopotul se deplasează; mărind ``\sigma`` el devine mai lat și mai turtit, pentru că aria totală rămîne ``1``.
* Cu ``a = \mu - \sigma`` și ``b = \mu + \sigma`` probabilitatea este ``0.683``, oricare ar fi ``\mu`` și ``\sigma``: contează doar scorurile ``z``.
* Densitatea nu este o probabilitate: pentru ``\sigma`` mic, ``f(\mu)`` poate fi mai mare decît ``1``; doar ariile sînt probabilități.

### ✅ Verificare rapidă
Masa are distribuția ``\mathcal{N}(20, 2)``. Ce proporție din păsări cîntăresc peste ``24`` g? Dar sub ``16`` g? Verificați cu glisoarele.
"""

# ╔═╡ 1e6e5466-6eed-45ad-986f-268f5a6b0d18
hint(md"``24`` g și ``16`` g sînt la ``z = \pm 2``. Între ele se află aproximativ ``95\%`` din păsări, iar restul de ``5\%`` se împarte egal între cele două cozi (clopotul este simetric): aproximativ ``2.3\%`` peste ``24`` g și tot atîtea sub ``16`` g.")

# ╔═╡ a1b2c3d4-0025-4a00-8000-000000000032
md"""
## 📝 6. Recapitulare și exerciții

### 🧠 Recapitulare
- 📏 **Tendința centrală:** media ``\overline{x}``, mediana, modul. **Dispersia:** varianța ``s^2``, deviația standard ``s``, cuartilele și ``IQR``. Mediana și ``IQR`` sînt robuste la valori extreme, media și ``s`` nu.
- 📊 Variabilele numerice se vizualizează prin histograme și diagrame cu mustăți, cele categoriale prin diagrame cu bare.
- 🔗 Două variabile categoriale se compară cu un **tabel de contingență** (proporții pe linii, risc relativ); două variabile numerice cu o **diagramă de împrăștiere**, **coeficientul de corelație** ``r`` și **dreapta celor mai mici pătrate**. Corelația nu dovedește cauzalitatea.
- 🔢 Numărare: regula produsului, ``P_n = n!``, ``A_n^k = \frac{n!}{(n - k)!}``, ``C_n^k = \frac{n!}{k!\,(n - k)!}``.
- 🎲 **Probabilitatea** este limita frecvențelor relative. ``P(E \mid F) = P(E \cap F)/P(F)``; independență: ``P(E \cap F) = P(E)\,P(F)``; formula probabilității totale; **formula lui Bayes** inversează condiționarea, iar la prevalență mică majoritatea rezultatelor pozitive sînt fals pozitive.
- 📦 **Binomiala** ``\mathrm{Bin}(n, p)`` numără succesele din ``n`` încercări independente (media ``n\,p``). **Normala** ``\mathcal{N}(\mu, \sigma)`` descrie măsurători; probabilitățile sînt arii sub densitate.

| Concept | Formula | Exemplu biologic |
| :--- | :--- | :--- |
| **Media și deviația standard** | ``\overline{x} = \frac1n\sum x_i``, ``s^2 = \frac{1}{n - 1}\sum (x_i - \overline{x})^2`` | paraziții de pe libelule |
| **Corelație și regresie** | ``r \in [-1, 1]``; ``a = \frac{\sum (x_i - \overline{x})(y_i - \overline{y})}{\sum (x_i - \overline{x})^2}``, ``b = \overline{y} - a\,\overline{x}`` | fumat și cancer pulmonar; relația specii–suprafață (Exercițiul 2) |
| **Combinări** | ``\binom{n}{k} = \frac{n!}{k!\,(n - k)!}`` | variantele de HIV transmise |
| **Probabilitate condiționată** | ``P(E \mid F) = \frac{P(E \cap F)}{P(F)}`` | purtătorii unei boli recesive |
| **Formula lui Bayes** | ``P(F \mid E) = \frac{P(E \mid F)\,P(F)}{P(E)}`` | testele de diagnostic |
| **Binomiala** | ``P(X = k) = \binom{n}{k}p^k(1 - p)^{n - k}`` | germinarea semințelor |
| **Normala** | ``P(a \le X \le b) = \int_a^b f(x)\,dx`` | masa corporală |

- 🔭 În Cursul 12 vom defini precis variabilele aleatoare discrete și continue și vom studia alte distribuții (Poisson, geometrică, exponențială, Weibull); în Cursul 13, **legea numerelor mari** și **teorema limită centrală**.

---
### ✍️ Exerciții
**Exercițiul 1 (statistică descriptivă).** Numărul de ouă din ``15`` cuiburi este ``4, 5, 5, 6, 6, 6, 7, 7, 7, 7, 8, 8, 9, 10, 14``.

a) Calculați media, mediana și modul.

b) Calculați cuartilele ca mediane ale celor două jumătăți (fără valoarea din mijloc) și ``IQR``. Există valori aberante?

c) Verificați cu codul de mai jos și explicați eventualele diferențe.
"""

# ╔═╡ 75215987-8536-4262-8298-9198a9d18eba
# EXERCIȚIUL 1: modificați datele și rulați
let
	oua = [4, 5, 5, 6, 6, 6, 7, 7, 7, 7, 8, 8, 9, 10, 14]
	(media = mean(oua), mediana = median(oua), modul = mode(oua),
		deviatia_standard = round(std(oua), digits = 2), Q1 = quantile(oua, 0.25),
		Q3 = quantile(oua, 0.75), IQR = iqr(oua))
end

# ╔═╡ c636964e-2105-4fc9-8372-b210310a42f9
hint(md"a) Suma este ``109``, deci media ``109/15 \approx 7.27``; mediana este a ``8``-a valoare, ``7``; modul ``7``. b) Jumătatea de jos: ``4, 5, 5, 6, 6, 6, 7``, cu mediana ``Q_1 = 6``; jumătatea de sus: ``7, 7, 8, 8, 9, 10, 14``, cu ``Q_3 = 8``; ``IQR = 2``. Limita de sus pentru valori aberante este ``8 + 1.5 \cdot 2 = 11``, deci cuibul cu ``14`` ouă este o valoare aberantă (poate două femele au depus ouă în același cuib, sau o eroare de notare: valorile aberante trebuie verificate, nu șterse automat). c) Aici Julia obține aceleași cuartile; în general convențiile pot diferi puțin.")

# ╔═╡ 1fbeec0b-74a6-4558-af88-3b610bffce20
md"""
**Exercițiul 2 (relația specii–suprafață).** Numărul de specii ``S`` de pe o insulă crește cu suprafața ``A`` a insulei aproximativ după o lege de putere, ``S = c\,A^z`` (O. Arrhenius, 1921), cu ``z`` de obicei între ``0.2`` și ``0.35``. Pentru cinci insule (date ipotetice):

| Suprafața ``A`` (km²) | ``1`` | ``10`` | ``100`` | ``1000`` | ``10\,000`` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Numărul de specii ``S`` | ``11`` | ``19`` | ``42`` | ``76`` | ``165`` |

a) Arătați că, logaritmînd, ``\log S = \log c + z\,\log A``: în coordonatele ``(\log A, \log S)`` punctele ar trebui să fie pe o dreaptă.

b) Folosiți codul de mai jos pentru a estima ``z`` și ``c`` prin regresie liniară.

c) Cîte specii prezice modelul pentru o insulă de ``5000`` km²? De cîte ori trebuie mărită suprafața unei rezervații pentru a dubla numărul de specii?
"""

# ╔═╡ f2526559-2fd5-4c06-b1b4-fb14996dd91c
# EXERCIȚIUL 2: regresia în coordonate logaritmice
let
	A = [1, 10, 100, 1000, 10000]
	S = [11, 19, 42, 76, 165]
	x, y = log10.(A), log10.(S)
	z, logc = regresie(x, y)

	fig = Figure(size = (1000, 420))
	ax1 = Axis(fig[1, 1], title = "Coordonate obișnuite", xlabel = "Suprafața A (km²)",
		ylabel = "Numărul de specii S")
	As = range(1, 10000, length = 400)
	lines!(ax1, As, 10^logc .* As .^ z, color = :royalblue, linewidth = 2.5)
	scatter!(ax1, A, S, color = :crimson, markersize = 12)
	ax2 = Axis(fig[1, 2], title = "Coordonate logaritmice",
		subtitle = @sprintf("log S = %.3f + %.3f log A,  r = %.4f", logc, z, cor(x, y)),
		xlabel = "log₁₀ A", ylabel = "log₁₀ S")
	lines!(ax2, [0, 4], logc .+ z .* [0, 4], color = :royalblue, linewidth = 2.5)
	scatter!(ax2, x, y, color = :crimson, markersize = 12)
	fig
end

# ╔═╡ 8dab42a2-abff-444d-a201-1e15d2a0c83e
hint(md"a) ``\log S = \log(c\,A^z) = \log c + z\log A``. b) Regresia dă ``z \approx 0.30`` și ``\log_{10} c \approx 1.02``, adică ``c \approx 10.4``, cu ``r \approx 0.998``. c) ``S \approx 10.4 \cdot 5000^{0.3} \approx 129`` de specii. Dublarea lui ``S`` cere ``k^z = 2``, adică ``k = 2^{1/z} = 2^{1/0.3} \approx 10``: suprafața trebuie mărită de aproximativ ``10`` ori. Invers, distrugerea a ``90\%`` dintr-un habitat duce, pe termen lung, la pierderea a aproximativ jumătate din specii, un argument folosit în biologia conservării.")

# ╔═╡ b70d73f8-d086-4f86-8776-4dc9e074c554
md"""
**Exercițiul 3 (al doilea test).** Pentru testul din secțiunea 4.4 (prevalența ``1\%``, sensibilitatea ``99\%``, specificitatea ``95\%``), un pacient pozitiv repetă testul, iar al doilea rezultat este independent de primul (condiționat de starea pacientului). Care este probabilitatea ca pacientul să fie bolnav, dacă și al doilea test este pozitiv?

*Indicație:* folosiți formula lui Bayes cu „prevalența” egală cu ``P(B \mid +)`` de după primul test.
"""

# ╔═╡ fdd85a2a-8bc6-4878-b858-274cfc695f2c
hint(md"După primul test ``P(B \mid +) \approx 0.167``. Al doilea test: ``P(B \mid ++) = \dfrac{0.99 \cdot 0.167}{0.99 \cdot 0.167 + 0.05 \cdot 0.833} \approx \dfrac{0.165}{0.207} \approx 0.80``. Probabilitatea a crescut de la ``1\%`` la ``17\%`` și apoi la ``80\%``: formula lui Bayes descrie cum se **actualizează** o probabilitate cînd primim informații noi.")

# ╔═╡ d8cf8d26-3ca3-43dd-9bd5-99a6f1d413ac
md"""
**Exercițiul 4 (consiliere genetică).** Ana și părinții ei sînt sănătoși, dar fratele ei are fibroză chistică (boală recesivă).

a) Care este probabilitatea ca Ana să fie purtătoare (``Aa``)?

b) Partenerul Anei este purtător cunoscut. Care este probabilitatea ca primul lor copil să fie bolnav?

c) Primul copil s-a născut sănătos. Cum se schimbă probabilitatea ca Ana să fie purtătoare? *(Bayes)*
"""

# ╔═╡ 8f3844e7-04d2-4e91-8fb9-d31b20b3602d
hint(md"a) Fratele este ``aa``, deci ambii părinți sînt ``Aa``. Ana este sănătoasă, deci (secțiunea 4.2) ``P(\text{purtătoare}) = \frac23``. b) Copilul este bolnav doar dacă Ana este purtătoare **și** ambii părinți transmit ``a``: ``\frac23 \cdot \frac14 = \frac16``. c) ``P(\text{copil sănătos} \mid \text{purtătoare}) = \frac34`` și ``P(\text{copil sănătos} \mid AA) = 1``. Bayes: ``P(\text{purtătoare} \mid \text{copil sănătos}) = \dfrac{\frac34 \cdot \frac23}{\frac34 \cdot \frac23 + 1 \cdot \frac13} = \dfrac{1/2}{5/6} = \frac35``. Informația nouă a scăzut probabilitatea de la ``\frac23`` la ``\frac35``.")

# ╔═╡ afb13a3c-36f2-49f7-8065-16712779e688
md"""
**Exercițiul 5 (germinare).** O sămînță germinează cu probabilitatea ``0.8``, independent de celelalte. Semănăm ``10`` semințe.

a) Care este numărul mediu de semințe germinate?

b) Calculați probabilitatea ca cel puțin ``9`` semințe să germineze. Verificați cu codul de mai jos.

c) Cîte semințe trebuie semănate pentru ca probabilitatea să obținem cel puțin o plantă să fie de cel puțin ``99.9\%``?
"""

# ╔═╡ ccbce7fd-713d-43bc-b089-742b25415ef3
# EXERCIȚIUL 5: pdf(d, k) = P(X = k),  cdf(d, k) = P(X ≤ k)
let
	d = Binomial(10, 0.8)
	(media = mean(d), P_cel_putin_9 = pdf(d, 9) + pdf(d, 10), aceeasi_valoare = 1 - cdf(d, 8))
end

# ╔═╡ f5cb6054-26c3-4e8f-964c-4e01c0022b1e
hint(md"a) ``n\,p = 10 \cdot 0.8 = 8``. b) ``P(X \ge 9) = \binom{10}{9}\,0.8^9 \cdot 0.2 + 0.8^{10} \approx 0.268 + 0.107 = 0.376``. c) ``P(\text{nicio plantă}) = 0.2^n \le 0.001`` cere ``n \ge \ln 0.001 / \ln 0.2 \approx 4.3``, deci ``n = 5`` semințe (``0.2^5 = 0.00032``).")

# ╔═╡ Cell order:
# ╟─a1b2c3d4-0000-4a00-8000-000000000000
# ╟─a1b2c3d4-0000-4a00-8000-000000000001
# ╟─1b7fbb54-0a6f-43cd-97ae-60dc591c694f
# ╟─a1b2c3d4-0001-4a00-8000-000000000001
# ╟─57e054f2-78bd-4145-8718-8731f3dd5498
# ╟─07f87902-ff5c-4bec-821e-9b5fbb26a560
# ╟─a1b2c3d4-0002-4a00-8000-000000000002
# ╟─1ec6b65b-dcee-4845-b3f8-7d207d9e00b8
# ╟─0684c3db-fdd9-4c91-9801-f3bac7bfa73a
# ╠═a1b2c3d4-0004-4a00-8000-000000000004
# ╟─a1b2c3d4-0005-4a00-8000-000000000005
# ╟─a1b2c3d4-0006-4a00-8000-000000000006
# ╟─22e95842-e21c-4b96-b53c-00e16f885aff
# ╟─8795ad32-90da-4c07-bdbf-aa28da136ad4
# ╟─a1b2c3d4-0007-4a00-8000-000000000007
# ╟─a1b2c3d4-0008-4a00-8000-000000000008
# ╟─95c5f8cb-99fe-41ea-975d-ff427eb1a6d5
# ╟─a1b2c3d4-0010-4a00-8000-000000000010
# ╟─a1b2c3d4-0010-4a00-8000-000000000012
# ╟─a1b2c3d4-0010-4a00-8000-000000000013
# ╟─a1b2c3d4-0011-4a00-8000-000000000014
# ╟─691db749-1a5a-4e31-baec-97634f09aa4e
# ╟─c78b04a9-ac8b-42f4-b82d-d413a3c5ebbd
# ╟─a1b2c3d4-0012-4a00-8000-000000000015
# ╠═a1b2c3d4-0012-4a00-8000-000000000016
# ╟─2ee90f7f-16ae-48bb-9659-0eb843bda4d6
# ╟─7bfd3642-657a-4de9-9776-a46ed7853dc0
# ╟─a1b2c3d4-0012-4a00-8000-000000000017
# ╟─3a344f36-fab7-4e87-97f4-96ab337f2931
# ╟─9a61771b-3c52-4c81-a5c9-f3d5b9b6c849
# ╟─f7bdd40b-3cbb-4227-b3db-86d4484a3de0
# ╟─2be25b7a-559b-41fb-803d-506827ecc3f8
# ╟─8cfefe2b-04be-4d13-9207-724fc84c210b
# ╟─a1b2c3d4-0013-4a00-8000-000000000019
# ╟─a1b2c3d4-0016-4a00-8000-000000000023
# ╟─038f0109-40e1-4615-8e60-ec4b3abc6824
# ╟─44902784-5456-411d-a347-cd8ab833beae
# ╟─a1b2c3d4-0020-4a00-8000-000000000027
# ╟─a1b2c3d4-0023-4a00-8000-000000000030
# ╟─4c13dc05-a6fb-4b26-9b8c-96eced792095
# ╟─1e6e5466-6eed-45ad-986f-268f5a6b0d18
# ╟─a1b2c3d4-0025-4a00-8000-000000000032
# ╠═75215987-8536-4262-8298-9198a9d18eba
# ╟─c636964e-2105-4fc9-8372-b210310a42f9
# ╟─1fbeec0b-74a6-4558-af88-3b610bffce20
# ╠═f2526559-2fd5-4c06-b1b4-fb14996dd91c
# ╟─8dab42a2-abff-444d-a201-1e15d2a0c83e
# ╟─b70d73f8-d086-4f86-8776-4dc9e074c554
# ╟─fdd85a2a-8bc6-4878-b858-274cfc695f2c
# ╟─d8cf8d26-3ca3-43dd-9bd5-99a6f1d413ac
# ╟─8f3844e7-04d2-4e91-8fb9-d31b20b3602d
# ╟─afb13a3c-36f2-49f7-8065-16712779e688
# ╠═ccbce7fd-713d-43bc-b089-742b25415ef3
# ╟─f5cb6054-26c3-4e8f-964c-4e01c0022b1e
