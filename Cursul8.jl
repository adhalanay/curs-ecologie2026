### A Pluto.jl notebook ###
# v1.0.4

#> [frontmatter]
#> title = "Cursul VIII"
#> description = "Sisteme liniare și stabilitatea echilibrelor"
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
	using LinearAlgebra
	using Printf

	CairoMakie.activate!(type = "png", px_per_unit = 2)
	set_theme!(theme_minimal())
	TableOfContents()
end

# ╔═╡ a1b2c3d4-0000-4a00-8000-000000000001
WidthOverDocs()

# ╔═╡ a777496a-b080-4bb3-b9e6-0d6d2489dd5c
begin
	# stările x₀, x₁, …, xₙ ale sistemului discret x_{n+1} = M x_n (Cursul 7)
	function iteratii(M, x0, n)
		stari = [float.(x0)]
		for _ in 1:n
			push!(stari, M * stari[end])
		end
		stari
	end

	# soluția exactă a sistemului continuu x' = M x pe [0, T]: x(t) = exp(tM) x₀, unde exp(tM)
	# este exponențiala matricei (funcția exp din LinearAlgebra); ne oprim dacă soluția
	# iese din pătratul [-lim, lim]²
	function solutie(M, x0, T; lim = Inf, n = 600)
		ts = range(0, T, length = n)
		X = [exp(t * M) * float.(x0) for t in ts]
		k = findfirst(x -> maximum(abs, x) > lim, X)
		isnothing(k) ? (ts, X) : (ts[1:k], X[1:k])
	end

	# cîmpul de vectori al sistemului x' = M x, desenat prin linii de curent (Cursul 5)
	function cimp!(ax, M, lim; densitate = 1.0)
		iszero(M) && return nothing
		streamplot!(ax, p -> Point2f(M[1, 1] * p[1] + M[1, 2] * p[2], M[2, 1] * p[1] + M[2, 2] * p[2]),
			-lim .. lim, -lim .. lim, colormap = [:gray85, :gray35],
			linewidth = 1, arrow_size = 9, density = densitate)
	end

	# punct de echilibru: negru dacă este stabil, alb dacă este instabil, gri în cazurile limită
	echilibru!(ax, x, y, stabil) = scatter!(ax, [x], [y], markersize = 16,
		strokewidth = 2.5, strokecolor = :black,
		color = isnothing(stabil) ? :gray60 : stabil ? :black : :white)

	# tipul echilibrului (0, 0) al sistemului x' = M x, citit din urmă și determinant
	# (secțiunea 4); al doilea rezultat: true = stabil, false = instabil, nothing = caz limită
	function tip_continuu(M; ε = 1e-9)
		τ, Δ = tr(M), det(M)
		Δ < -ε && return "punct șa", false
		abs(Δ) <= ε && return "caz degenerat (det M = 0)", nothing
		abs(τ) <= ε && return "centru", nothing
		δ = τ^2 - 4Δ
		stabil = τ < 0
		if δ < -ε
			return stabil ? "spirală stabilă" : "spirală instabilă", stabil
		end
		nume = abs(δ) <= ε ? "nod degenerat" : "nod"
		nume * (stabil ? " stabil" : " instabil"), stabil
	end

	# o valoare proprie scrisă pe scurt: -0.20 sau, pentru o pereche complexă, -0.20 ± 0.98i
	fmtλ(z) = abs(imag(z)) < 1e-9 ? @sprintf("%.2f", real(z)) :
		@sprintf("%.2f ± %.2fi", real(z), abs(imag(z)))
	nothing
end

# ╔═╡ a1b2c3d4-0001-4a00-8000-000000000001
md"""
# ⚖️ Cursul 8 — Sisteme liniare și stabilitatea echilibrelor
"""

# ╔═╡ 26fdb0db-1b37-4660-8912-fb3382a82ad5
md"""
## 🎯 Obiectivele lecției
1. Să rezolvăm sistemele liniare **discrete** ``\mathbf{x}_{n+1} = M\mathbf{x}_n`` și **continue** ``\mathbf{x}' = M\mathbf{x}`` cu ajutorul valorilor și vectorilor proprii.
2. Să formulăm **criteriile de stabilitate**, ``\lvert\lambda\rvert < 1`` în timp discret și ``\operatorname{Re}\lambda < 0`` în timp continuu, și să înțelegem de unde vine diferența.
3. Să interpretăm **valorile proprii complexe**: rotații, spirale, centre și valuri de generații.
4. Să citim tipul și stabilitatea unui echilibru direct din **urma** și **determinantul** matricei.
5. Să aplicăm aceste criterii unei populații care trăiește într-un habitat bun și într-unul prost, între care indivizii migrează.
"""

# ╔═╡ bf0fa9ee-0444-470d-8dab-c008b52ea412
md"""
## 🔁 0. Ce știm deja
* **Cursul 5:** echilibrul ``(0, 0)`` al unui sistem liniar din plan, ``x' = ax + by``, ``y' = cx + dy``, poate fi de șase tipuri: nod stabil sau instabil, punct șa, spirală stabilă sau instabilă, centru. Tipul l-am recunoscut **din desen**. La arcul cu frecare ``x' = v``, ``v' = -x - c\,v`` am observat două valori speciale ale frecării: ``c = 0`` (centru) și ``c = 2`` (de aici încolo arcul nu mai oscilează).
* **Cursul 7:** soluția modelului matricial ``\mathbf{x}_{n+1} = L\,\mathbf{x}_n`` este ``\mathbf{x}_n = c_1\lambda_1^n\mathbf{v}_1 + c_2\lambda_2^n\mathbf{v}_2``, unde ``\lambda_{1,2}`` sînt rădăcinile **ecuației caracteristice** ``\lambda^2 - (\operatorname{tr} L)\,\lambda + \det L = 0``, iar ``\mathbf{v}_{1,2}`` sînt vectorii proprii. Am amînat două cazuri: ecuația caracteristică are **rădăcini complexe** sau o **rădăcină dublă**.

**Două întrebări pentru azi:**
1. 🧭 Cum citim tipul și stabilitatea unui echilibru **direct din coeficienții matricei**, fără să desenăm și fără să simulăm?
2. 🏝️ O populație trăiește în două fragmente de habitat, unul bun și unul prost, iar indivizii migrează între ele. Poate migrația să ducă la dispariția întregii populații?
"""

# ╔═╡ 6c344f5e-bb21-4950-8fe0-b85aabfae3b8
md"""
## 🧩 1. Sisteme decuplate

### 1.1. O singură variabilă, în timp discret și în timp continuu
Recapitulăm modelele de creștere cu o singură variabilă (Cursurile 3 și 4):

| | Timp discret: ``x_{n+1} = \lambda\,x_n`` | Timp continuu: ``x' = \lambda\,x`` |
| :--- | :--- | :--- |
| soluția | ``x_n = \lambda^n x_0`` | ``x(t) = e^{\lambda t} x_0`` |
| ``x \to 0`` dacă | ``\lvert\lambda\rvert < 1`` | ``\lambda < 0`` |
| ``\lvert x\rvert`` crește dacă | ``\lvert\lambda\rvert > 1`` | ``\lambda > 0`` |
| ``x`` își schimbă semnul? | da, la fiecare pas, dacă ``\lambda < 0`` | niciodată |

**De ce pragurile sînt diferite?** Să privim soluția continuă doar la momentele întregi ``t = 0, 1, 2, \dots``:
```math
x(n) = e^{\lambda n}x_0 = \left(e^{\lambda}\right)^n x_0 .
```
Obținem un model discret cu factorul ``\mu = e^{\lambda}``. Cum ``e^{\lambda} < 1 \iff \lambda < 0``, pragul ``\lambda = 0`` al timpului continuu corespunde pragului ``\mu = 1`` al timpului discret. În plus, ``e^{\lambda} > 0`` întotdeauna: un model continuu cu o singură variabilă nu poate produce salturile de o parte și de alta a lui ``0`` pe care le face modelul discret cu ``\lambda < 0``.

### 1.2. Două variabile care nu interacționează
Cel mai simplu sistem cu două variabile are o **matrice diagonală**: fiecare variabilă evoluează independent de cealaltă,
```math
M = \begin{pmatrix} \lambda_1 & 0 \\ 0 & \lambda_2 \end{pmatrix}: \qquad
\begin{aligned}
x_{n+1} &= \lambda_1 x_n \\ y_{n+1} &= \lambda_2 y_n
\end{aligned}
\qquad \text{sau} \qquad
\begin{aligned}
x' &= \lambda_1 x \\ y' &= \lambda_2 y .
\end{aligned}
```
Soluțiile sînt ``(\lambda_1^n x_0,\ \lambda_2^n y_0)``, respectiv ``(e^{\lambda_1 t}x_0,\ e^{\lambda_2 t}y_0)``. Axele sînt **direcții proprii** (``M\mathbf{e}_1 = \lambda_1\mathbf{e}_1``, ``M\mathbf{e}_2 = \lambda_2\mathbf{e}_2``), iar echilibrul ``(0, 0)`` este stabil numai dacă **ambele** componente tind la ``0``.

### 🎛️ Experimentați
Aceleași două numere ``\lambda_1, \lambda_2`` sînt folosite în stînga ca factori ai unui model discret și în dreapta ca rate ale unui model continuu. Punctele colorate de pe cercul de rază ``2`` sînt stările inițiale. Echilibrul este desenat cu negru dacă este stabil și cu alb dacă este instabil.

``\lambda_1``: $(@bind λ₁_s PlutoUI.Slider(-1.5:0.1:1.5, show_value=true, default=0.5))

``\lambda_2``: $(@bind λ₂_s PlutoUI.Slider(-1.5:0.1:1.5, show_value=true, default=-0.5))
"""

# ╔═╡ 79ad03e6-6e9c-4a05-96bd-398da77fcae3
let
	M = [λ₁_s 0.0; 0.0 λ₂_s]
	ρ = max(abs(λ₁_s), abs(λ₂_s))     # cel mai mare modul
	σ = max(λ₁_s, λ₂_s)               # cea mai mare valoare proprie
	stab_d = ρ ≈ 1 ? nothing : ρ < 1
	stab_c = abs(σ) < 1e-9 ? nothing : σ < 0
	text_d = isnothing(stab_d) ? "caz limită: cel mai mare |λ| este 1" :
		stab_d ? "(0, 0) stabil: |λ₁| < 1 și |λ₂| < 1" : "(0, 0) instabil: |λ₁| > 1 sau |λ₂| > 1"
	text_c = isnothing(stab_c) ? "caz limită: cea mai mare valoare proprie este 0" :
		stab_c ? "(0, 0) stabil: λ₁ < 0 și λ₂ < 0" : "(0, 0) instabil: λ₁ > 0 sau λ₂ > 0"
	porniri = [[2cosd(φ), 2sind(φ)] for φ in 22.5:45:360]
	culori = Makie.wong_colors()

	fig = Figure(size = (1200, 580))
	ax1 = Axis(fig[1, 1], title = "Timp discret: xₙ₊₁ = λ₁ xₙ,  yₙ₊₁ = λ₂ yₙ", subtitle = text_d,
		xlabel = "x", ylabel = "y", aspect = 1, limits = (-3, 3, -3, 3))
	ax2 = Axis(fig[1, 2], title = "Timp continuu: x' = λ₁ x,  y' = λ₂ y", subtitle = text_c,
		xlabel = "x", ylabel = "y", aspect = 1, limits = (-3, 3, -3, 3))
	cimp!(ax2, M, 3, densitate = 0.7)
	for (k, x0) in enumerate(porniri)
		cul = culori[mod1(k, length(culori))]
		P = iteratii(M, x0, 25)
		lines!(ax1, first.(P), last.(P), color = (cul, 0.3), linewidth = 1)
		scatter!(ax1, first.(P), last.(P), color = cul, markersize = 7)
		_, X = solutie(M, x0, 10; lim = 4)
		lines!(ax2, first.(X), last.(X), color = cul, linewidth = 2.5)
		scatter!(ax2, [x0[1]], [x0[2]], color = cul, markersize = 10)
	end
	echilibru!(ax1, 0, 0, stab_d)
	echilibru!(ax2, 0, 0, stab_c)
	fig
end

# ╔═╡ 75924dbc-5837-4f7b-bd1e-14268370cc94
md"""
### 🤔 Ce am observat?
* Pentru ``\lambda_1 = 0.5``, ``\lambda_2 = -0.5`` modelul discret are un echilibru **stabil** (``0.5^n`` și ``(-0.5)^n`` tind la ``0``), iar modelul continuu un **punct șa** (``e^{0.5t}`` crește). Aceleași numere, concluzii diferite: contează dacă timpul curge în pași sau continuu.
* În timp discret, cu ``\lambda_2 < 0``, punctele sar la fiecare pas de o parte și de alta a axei ``Ox``. În timp continuu traiectoriile nu traversează niciodată axele: o traiectorie care pornește de pe o axă rămîne pe ea.
* Pe termen lung traiectoriile se aliniază cu axa al cărei factor are modulul cel mai mare (discret), respectiv cu axa ratei celei mai mari (continuu): direcția **dominantă** din Cursul 7.

### ✅ Verificare rapidă
Pentru ce valori ale lui ``\lambda_1`` și ``\lambda_2`` echilibrul ``(0, 0)`` este stabil **atît** pentru modelul discret, **cît și** pentru cel continuu? Ce face modelul discret în acest caz?
"""

# ╔═╡ 5006f2a9-4eb9-413c-8070-99bc0cba9346
hint(md"Discret: ``\lvert\lambda_1\rvert < 1`` și ``\lvert\lambda_2\rvert < 1``; continuu: ``\lambda_1 < 0`` și ``\lambda_2 < 0``. Ambele condiții sînt îndeplinite pentru ``-1 < \lambda_1 < 0`` și ``-1 < \lambda_2 < 0``. În modelul discret ambele componente își schimbă semnul la fiecare pas, deci punctele sar dintr-un cadran în cadranul opus, apropiindu-se de origine.")

# ╔═╡ ead8bfb8-7b41-4c30-a0ef-1e73b586885a
md"""
## 🔄 2. Valori proprii reale: decuplarea prin schimbarea bazei

### 2.1. Soluția sistemului continuu
Pentru o matrice oarecare ``M = \begin{pmatrix} a & b \\ c & d \end{pmatrix}`` variabilele sînt **cuplate**: viteza lui ``x`` depinde și de ``y``. Ca în Cursul 7, căutăm direcțiile pe care mișcarea este simplă, adică soluții de forma
```math
\mathbf{x}(t) = e^{\lambda t}\,\mathbf{v},
```
care rămîn tot timpul pe dreapta lui ``\mathbf{v}`` și doar se alungesc sau se scurtează. Înlocuind în ``\mathbf{x}' = M\mathbf{x}``, obținem
```math
\lambda\,e^{\lambda t}\,\mathbf{v} = M\,e^{\lambda t}\,\mathbf{v} \quad\Longleftrightarrow\quad M\mathbf{v} = \lambda\mathbf{v} .
```
Deci ``\lambda`` trebuie să fie o **valoare proprie**, iar ``\mathbf{v}`` un **vector propriu** al lui ``M``: exact obiectele din Cursul 7. Dacă ``M`` are două valori proprii reale distincte, vectorii proprii formează o bază și, prin liniaritate, **orice** soluție este
```math
\mathbf{x}(t) = c_1\,e^{\lambda_1 t}\,\mathbf{v}_1 + c_2\,e^{\lambda_2 t}\,\mathbf{v}_2 ,
```
cu ``c_1, c_2`` determinați de starea inițială: ``\mathbf{x}(0) = c_1\mathbf{v}_1 + c_2\mathbf{v}_2``. Este formula din Cursul 7, în care ``\lambda^n`` a fost înlocuit cu ``e^{\lambda t}``.

> 💡 **Schimbarea bazei.** Scriem starea în baza vectorilor proprii: ``\mathbf{x} = u_1\mathbf{v}_1 + u_2\mathbf{v}_2``. Noile coordonate satisfac ``u_1' = \lambda_1 u_1`` și ``u_2' = \lambda_2 u_2``: în această bază sistemul este **decuplat**, ca în secțiunea 1. Cu matricea ``P`` care are vectorii proprii pe coloane și matricea diagonală ``D`` a valorilor proprii, ``M = P\,D\,P^{-1}`` (**diagonalizarea** matricei). Valorile proprii spun **cît de repede** crește sau descrește fiecare componentă, iar vectorii proprii **pe ce direcții**.

### 2.2. Exemplu: migrația între două fragmente de habitat
O specie trăiește în două fragmente de habitat identice, cu densitățile ``x`` și ``y``. În fiecare fragment mortalitatea depășește natalitatea (rata netă de creștere este ``-1``), iar fiecare individ trece în celălalt fragment cu rata ``1``, deci fluxul net spre primul fragment este ``y - x``:
```math
\begin{aligned}
x' &= -x + (y - x) = -2x + y \\
y' &= -y + (x - y) = x - 2y
\end{aligned}
\qquad\Longrightarrow\qquad
M = \begin{pmatrix} -2 & 1 \\ 1 & -2 \end{pmatrix} .
```
Avem ``\operatorname{tr} M = -4`` și ``\det M = 3``, deci ecuația caracteristică ``\lambda^2 + 4\lambda + 3 = 0`` are rădăcinile ``\lambda_1 = -1`` și ``\lambda_2 = -3``. Vectorii proprii:
* ``\lambda_1 = -1``: ``-x + y = 0``, deci ``\mathbf{v}_1 = (1, 1)``;
* ``\lambda_2 = -3``: ``x + y = 0``, deci ``\mathbf{v}_2 = (1, -1)``.

Soluția este
```math
\begin{pmatrix} x(t) \\ y(t) \end{pmatrix} = c_1\,e^{-t}\begin{pmatrix} 1 \\ 1 \end{pmatrix} + c_2\,e^{-3t}\begin{pmatrix} 1 \\ -1 \end{pmatrix},
\qquad c_1 = \frac{x_0 + y_0}{2}, \quad c_2 = \frac{x_0 - y_0}{2} .
```
Vectorii proprii au o interpretare biologică: ``x + y = 2c_1e^{-t}`` este **populația totală**, care scade doar din cauza mortalității (migrația nu schimbă totalul), iar ``x - y = 2c_2e^{-3t}`` este **diferența** dintre fragmente, pe care migrația o șterge de trei ori mai repede. Ambele valori proprii sînt negative, deci echilibrul ``(0, 0)`` este un **nod stabil**.
"""

# ╔═╡ f42d346a-dbb8-4415-941f-54adb4666bbb
let
	M = [-2.0 1.0; 1.0 -2.0]
	fig = Figure(size = (1200, 540))
	ax1 = Axis(fig[1, 1], title = "Două fragmente de habitat: x' = −2x + y,  y' = x − 2y",
		subtitle = "valorile proprii −1 și −3: nod stabil",
		xlabel = "x (fragmentul 1)", ylabel = "y (fragmentul 2)", aspect = 1, limits = (-3, 3, -3, 3))
	cimp!(ax1, M, 3, densitate = 0.7)
	lines!(ax1, [-3, 3], [-3, 3], color = :purple, linestyle = :dash, linewidth = 2)
	lines!(ax1, [-3, 3], [3, -3], color = :seagreen, linestyle = :dash, linewidth = 2)
	text!(ax1, 2.0, 2.0, text = "v₁ = (1, 1), λ = −1 (lent)", color = :purple,
		align = (:right, :bottom), offset = (-6, 6), fontsize = 15)
	text!(ax1, 2.0, -2.0, text = "v₂ = (1, −1), λ = −3 (rapid)", color = :seagreen,
		align = (:right, :top), offset = (-6, -6), fontsize = 15)
	for φ in 15:30:345
		x0 = [2.8cosd(φ), 2.8sind(φ)]
		_, X = solutie(M, x0, 8)
		lines!(ax1, first.(X), last.(X), color = :crimson, linewidth = 2)
		scatter!(ax1, [x0[1]], [x0[2]], color = :crimson, markersize = 8)
	end
	echilibru!(ax1, 0, 0, true)

	ts, X = solutie(M, [3.0, 0.0], 5)
	ax2 = Axis(fig[1, 2], title = "Toți indivizii pornesc din fragmentul 1",
		subtitle = "x(0) = 3, y(0) = 0", xlabel = "Timp (t)", ylabel = "Densitate")
	lines!(ax2, ts, first.(X), color = :royalblue, linewidth = 2.5, label = "x(t), fragmentul 1")
	lines!(ax2, ts, last.(X), color = :darkorange, linewidth = 2.5, label = "y(t), fragmentul 2")
	lines!(ax2, ts, 1.5 .* exp.(-ts), color = :purple, linestyle = :dash, linewidth = 2,
		label = "media (x + y)/2 = 1.5 e⁻ᵗ")
	axislegend(ax2, position = :rt)
	fig
end

# ╔═╡ 60a9d942-25ff-47c3-beed-60a83989a582
md"""
**Ce observăm:** traiectoriile se apropie întîi repede de diagonala ``y = x`` (termenul cu ``e^{-3t}`` dispare) și apoi alunecă de-a lungul ei spre origine. În dreapta, după aproximativ două unități de timp densitățile din cele două fragmente sînt practic egale și scad împreună, ca ``1.5\,e^{-t}``. Pe termen lung domină valoarea proprie cu **partea reală cea mai mare**, aici ``\lambda_1 = -1``: în timp continuu ea joacă rolul valorii proprii dominante din Cursul 7. (Am desenat tot planul, deși doar cadranul ``x, y \ge 0`` are sens biologic.)

### ✅ Verificare rapidă
Pentru ``M = \begin{pmatrix} 1 & 2 \\ 2 & 1 \end{pmatrix}`` calculați valorile și vectorii proprii și scrieți soluția sistemului ``\mathbf{x}' = M\mathbf{x}``. Ce tip are echilibrul? Din ce stări inițiale soluția tinde la ``(0, 0)``?
"""

# ╔═╡ 67d2ae9d-8e79-4e4a-87ae-c813630a6048
hint(md"``\operatorname{tr} M = 2``, ``\det M = -3``, deci ``\lambda^2 - 2\lambda - 3 = 0``, cu ``\lambda_1 = 3``, ``\mathbf{v}_1 = (1, 1)`` și ``\lambda_2 = -1``, ``\mathbf{v}_2 = (1, -1)``. Soluția: ``\mathbf{x}(t) = c_1e^{3t}(1, 1) + c_2e^{-t}(1, -1)``. O valoare proprie pozitivă și una negativă: **punct șa**. Soluția tinde la ``(0, 0)`` doar dacă ``c_1 = 0``, adică pentru stările inițiale de pe dreapta ``y = -x``; toate celelalte pleacă de-a lungul direcției ``(1, 1)``.")

# ╔═╡ 607c13ee-571a-4077-9ef4-e105228a8785
md"""
## 🌀 3. Valori proprii complexe: rotații și spirale

### 3.1. Arcul cu frecare, explicat
Sistemul arcului cu frecare din Cursul 5 este liniar:
```math
\begin{pmatrix} x \\ v \end{pmatrix}' = \begin{pmatrix} 0 & 1 \\ -1 & -c \end{pmatrix}\begin{pmatrix} x \\ v \end{pmatrix},
\qquad \operatorname{tr} M = -c, \quad \det M = 1 .
```
Ecuația caracteristică ``\lambda^2 + c\,\lambda + 1 = 0`` are rădăcinile
```math
\lambda_{1,2} = \frac{-c \pm \sqrt{c^2 - 4}}{2} .
```
* Pentru ``c > 2`` ele sînt reale și negative (suma este ``-c < 0``, produsul ``1 > 0``): **nod stabil**.
* Pentru ``-2 < c < 2`` discriminantul este negativ, iar rădăcinile sînt **complexe conjugate**:
```math
\lambda_{1,2} = \alpha \pm i\beta, \qquad \alpha = -\frac{c}{2}, \quad \beta = \frac{\sqrt{4 - c^2}}{2} .
```

Ce înseamnă o valoare proprie complexă? Din formula lui **Euler**, ``e^{i\beta t} = \cos\beta t + i\,\sin\beta t``, rezultă
```math
e^{\lambda t} = e^{\alpha t}\left(\cos\beta t + i\,\sin\beta t\right) .
```
Formula ``c_1 e^{\lambda_1 t}\mathbf{v}_1 + c_2 e^{\lambda_2 t}\mathbf{v}_2`` rămîne valabilă cu numere complexe; combinînd cele două exponențiale conjugate obținem soluțiile reale. De exemplu, poziția arcului este
```math
x(t) = e^{\alpha t}\left(A\cos\beta t + B\sin\beta t\right) .
```
* **partea imaginară** ``\beta`` dă **oscilația**: o rotație completă durează ``2\pi/\beta``;
* **partea reală** ``\alpha`` dă **amplitudinea**, care se înmulțește cu ``e^{\alpha t}``: **spirală stabilă** dacă ``\alpha < 0``, **spirală instabilă** dacă ``\alpha > 0``, **centru** dacă ``\alpha = 0``.

Valorile speciale observate în Cursul 5 au deci o explicație simplă: la ``c = 0`` partea reală a valorilor proprii își schimbă semnul, iar la ``c = 2`` valorile proprii trec din complexe în reale.

### 🎛️ Experimentați
În stînga, cele două valori proprii în planul complex (zona verde: ``\operatorname{Re}\lambda < 0``); în mijloc, portretul de fază cu traiectoria care pornește din ``(2, 0)``; în dreapta, poziția ``x(t)`` și, punctat, amplitudinea ``\pm R\,e^{\alpha t}``.

Coeficientul de frecare ``c``: $(@bind c_fr PlutoUI.Slider(-1.0:0.05:3.0, show_value=true, default=0.4))
"""

# ╔═╡ 14ad8012-b881-46f7-b9c3-634dcc4797ae
let
	c = c_fr
	M = [0.0 1.0; -1.0 -c]
	λ = eigvals(M)
	tip, stabil = tip_continuu(M)
	ts, X = solutie(M, [2.0, 0.0], 20; lim = 3.5, n = 1000)

	fig = Figure(size = (1250, 450))
	ax1 = Axis(fig[1, 1], title = "Valorile proprii în planul complex",
		subtitle = "λ = " * join(unique(fmtλ.(λ)), ",  "),
		xlabel = "Re λ", ylabel = "Im λ", aspect = 1, limits = (-3.2, 1.2, -2.2, 2.2))
	poly!(ax1, Rect2f(-3.2, -2.2, 3.2, 4.4), color = (:seagreen, 0.12))
	text!(ax1, -3.1, 2.1, text = "Re λ < 0: stabil", color = :seagreen, align = (:left, :top), fontsize = 14)
	φ = range(0, 2π, length = 200)
	lines!(ax1, cos.(φ), sin.(φ), color = :gray60, linestyle = :dot)
	hlines!(ax1, 0, color = :gray70)
	vlines!(ax1, 0, color = :black, linewidth = 1.5)
	scatter!(ax1, real.(λ), imag.(λ), color = :crimson, markersize = 16)

	ax2 = Axis(fig[1, 2], title = @sprintf("Arcul cu frecare, c = %.2f", c), subtitle = tip,
		xlabel = "Poziția x", ylabel = "Viteza v", aspect = 1, limits = (-3, 3, -3, 3))
	cimp!(ax2, M, 3, densitate = 0.8)
	lines!(ax2, first.(X), last.(X), color = :crimson, linewidth = 3)
	scatter!(ax2, [2.0], [0.0], color = :crimson, markersize = 12)
	echilibru!(ax2, 0, 0, stabil)

	ax3 = Axis(fig[1, 3], title = "Poziția în timp", xlabel = "Timp (t)", ylabel = "x(t)",
		limits = (0, 20, -3.2, 3.2))
	hlines!(ax3, 0, color = :gray50, linestyle = :dash)
	if c^2 < 4
		α, β = -c / 2, sqrt(4 - c^2) / 2
		R = 2 * sqrt(1 + (α / β)^2)        # x(t) = e^{αt}(2 cos βt − (2α/β) sin βt)
		tt = range(0, 20, length = 400)
		lines!(ax3, tt, R .* exp.(α .* tt), color = :gray40, linestyle = :dot, linewidth = 2)
		lines!(ax3, tt, -R .* exp.(α .* tt), color = :gray40, linestyle = :dot, linewidth = 2)
	end
	lines!(ax3, ts, first.(X), color = :crimson, linewidth = 2.5)
	fig
end

# ╔═╡ 24ac0f68-1f1f-42ca-843b-a60a04de68d7
md"""
### 🤔 Ce am observat?
* Cît timp valorile proprii sînt complexe, ele stau pe **cercul unitate** (cercul punctat): ``\lvert\lambda\rvert^2 = \lambda\bar\lambda = \det M = 1``. Cînd ``c`` crește de la ``0`` la ``2``, ele alunecă spre stînga pe cerc, se întîlnesc în ``-1`` pentru ``c = 2`` și apoi se despart pe axa reală.
* Stabilitatea se schimbă exact cînd valorile proprii **traversează axa imaginară** (``c = 0``). În Cursul 6 am văzut ce se întîmplă în acest moment într-un sistem neliniar: se naște un ciclu limită (bifurcația Hopf a clarinetului).
* Pentru ``c = 2`` arcul revine în repaus fără să oscileze și mai repede decît pentru orice altă frecare (**amortizarea critică**, Exercițiul 3).

### 3.2. Rădăcina dublă
Pentru ``c = 2`` ecuația caracteristică ``\lambda^2 + 2\lambda + 1 = (\lambda + 1)^2 = 0`` are rădăcina dublă ``\lambda = -1``. Sistemul ``(M + I)\mathbf{v} = \mathbf{0}`` se reduce la ``v_1 + v_2 = 0``, deci există o **singură** direcție proprie, ``(1, -1)``, și soluția nu se mai poate scrie ca o combinație de două soluții ``e^{\lambda t}\mathbf{v}``. Ea are forma
```math
x(t) = (A + B\,t)\,e^{-t} ,
```
care tinde tot la ``0``, pentru că ``e^{-t}`` scade mai repede decît crește ``t``. Echilibrul este un **nod degenerat**, cazul de graniță dintre nod și spirală.

### 3.3. Valori proprii complexe în timp discret
Un număr complex se scrie în **formă polară** ``\lambda = r\,(\cos\theta + i\sin\theta) = r\,e^{i\theta}``, cu modulul ``r = \lvert\lambda\rvert`` și argumentul ``\theta``. Atunci ``\lambda^n = r^n e^{in\theta}``: la fiecare pas lungimea se înmulțește cu ``r``, iar unghiul crește cu ``\theta``. Exemplul tipic este matricea **rotație–scalare**
```math
R = r\begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{pmatrix},
```
care rotește orice vector cu unghiul ``\theta`` și îi înmulțește lungimea cu ``r``; valorile ei proprii sînt ``r\,e^{\pm i\theta}``. Orice matrice ``2 \times 2`` cu valori proprii complexe se comportă la fel, după o schimbare de bază (cercurile devin elipse). Echilibrul este stabil dacă ``r = \lvert\lambda\rvert < 1``.

Acesta este mecanismul **valurilor de generații** din Cursul 7: specia iteropară ``P`` avea valorile proprii complexe ``-\tfrac12 \pm \tfrac12 i``, cu ``r \approx 0.71`` și ``\theta = 135^\circ``, adică valuri cu perioada ``360^\circ/135^\circ \approx 2.7`` ani, care se sting cu factorul ``0.71`` pe an.

### 🎛️ Experimentați
Iterăm ``\mathbf{x}_{n+1} = R\,\mathbf{x}_n`` pornind din ``(1, 0)``; culoarea punctelor arată pasul ``n`` (de la violet la galben).

``r``: $(@bind r_rot PlutoUI.Slider(0.5:0.01:1.2, show_value=true, default=0.9))

``\theta`` (în grade): $(@bind θ_rot PlutoUI.Slider(0:5:180, show_value=true, default=30))
"""

# ╔═╡ 78b1ff52-97c0-4c6f-8c59-7041cdcd4609
let
	r, θ = r_rot, θ_rot
	R = r * [cosd(θ) -sind(θ); sind(θ) cosd(θ)]
	n = 40
	P = iteratii(R, [1.0, 0.0], n)
	perioada = θ == 0 ? "fără rotație" : @sprintf("o rotație completă la %.1f pași", 360 / θ)

	fig = Figure(size = (1200, 540))
	ax1 = Axis(fig[1, 1], title = @sprintf("Rotație cu %d° și scalare cu r = %.2f la fiecare pas", θ, r),
		subtitle = "valorile proprii: " * join(unique(fmtλ.(eigvals(R))), ",  ") * ";  " * perioada,
		xlabel = "x", ylabel = "y", aspect = 1, limits = (-2.2, 2.2, -2.2, 2.2))
	φ = range(0, 2π, length = 200)
	lines!(ax1, cos.(φ), sin.(φ), color = :gray60, linestyle = :dot)
	lines!(ax1, first.(P), last.(P), color = (:gray50, 0.5), linewidth = 1)
	scatter!(ax1, first.(P), last.(P), color = 0:n, colormap = :viridis, markersize = 10)
	echilibru!(ax1, 0, 0, r ≈ 1 ? nothing : r < 1)

	ax2 = Axis(fig[1, 2], title = "Prima componentă xₙ și amplitudinea ± rⁿ", xlabel = "Pasul (n)",
		ylabel = "xₙ", limits = (-0.5, n + 0.5, -2.2, 2.2))
	hlines!(ax2, 0, color = :gray50, linestyle = :dash)
	lines!(ax2, 0:n, r .^ (0:n), color = :gray40, linestyle = :dot, linewidth = 2)
	lines!(ax2, 0:n, -r .^ (0:n), color = :gray40, linestyle = :dot, linewidth = 2)
	scatterlines!(ax2, 0:n, first.(P), color = :royalblue, linewidth = 2, markersize = 8)
	fig
end

# ╔═╡ 12c1b371-c98d-4fc8-91e7-8e8af600954a
md"""
**Ce observăm:** pentru ``r < 1`` punctele se apropie în spirală de origine, pentru ``r > 1`` se îndepărtează, iar pentru ``r = 1`` rămîn pe cercul unitate (corespondentul discret al centrului). Componenta ``x_n`` oscilează între curbele ``\pm r^n``. Pentru ``\theta = 180^\circ`` valorile proprii sînt reale, ``\lambda = -r``: „rotația” cu ``180^\circ`` este schimbarea semnului din secțiunea 1.

### ✅ Verificare rapidă
Pentru ``M = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}`` calculați valorile proprii și primii patru iterați ai lui ``(1, 0)``. Care este perioada? Ce se schimbă pentru matricea ``0.9\,M``?
"""

# ╔═╡ ba807d81-6808-4ed2-9891-d7a6af295600
hint(md"``\operatorname{tr} M = 0``, ``\det M = 1``, deci ``\lambda^2 + 1 = 0`` și ``\lambda = \pm i``: ``r = 1``, ``\theta = 90^\circ``. Iterații: ``(1, 0) \to (0, 1) \to (-1, 0) \to (0, -1) \to (1, 0)``, deci perioada este ``4``. Pentru ``0.9\,M`` valorile proprii sînt ``\pm 0.9\,i``: aceeași rotație cu ``90^\circ``, dar lungimea se înmulțește cu ``0.9`` la fiecare pas, deci punctele se apropie în spirală de origine (după patru pași ajungem în ``(0.9^4, 0) \approx (0.66, 0)``).")

# ╔═╡ bf73be03-97d4-4dff-b83e-babe47c2c2dd
md"""
## 🗺️ 4. Harta urmă–determinant

### 4.1. Timp continuu
Pentru o matrice ``2 \times 2`` nu trebuie să calculăm valorile proprii ca să aflăm tipul echilibrului. Notăm ``\tau = \operatorname{tr} M`` și ``\Delta = \det M``. Ecuația caracteristică este ``\lambda^2 - \tau\lambda + \Delta = 0``, iar relațiile lui Viète dau
```math
\lambda_1 + \lambda_2 = \tau, \qquad \lambda_1\lambda_2 = \Delta, \qquad \text{cu discriminantul } \tau^2 - 4\Delta .
```
* ``\Delta < 0``: valorile proprii sînt reale, de semne opuse: **punct șa**.
* ``\Delta > 0`` și ``\tau^2 > 4\Delta``: reale, de același semn cu ``\tau``: **nod**, stabil dacă ``\tau < 0``, instabil dacă ``\tau > 0``.
* ``\Delta > 0`` și ``\tau^2 < 4\Delta``: complexe, cu partea reală ``\tau/2``: **spirală**, stabilă dacă ``\tau < 0``, instabilă dacă ``\tau > 0``; **centru** dacă ``\tau = 0``.
* Pe parabola ``\tau^2 = 4\Delta``: rădăcină dublă, **nod degenerat**.

> 📌 **Criteriul de stabilitate în timp continuu.** Echilibrul ``\mathbf{0}`` al sistemului ``\mathbf{x}' = M\mathbf{x}`` este stabil dacă **toate** valorile proprii au partea reală negativă și instabil dacă măcar una are partea reală pozitivă. Pentru o matrice ``2 \times 2``, ``\mathbf{0}`` este stabil dacă și numai dacă ``\operatorname{tr} M < 0`` și ``\det M > 0``.

### 🎛️ Experimentați
Modificați elementele matricei ``M = \begin{pmatrix} a & b \\ c & d \end{pmatrix}`` și urmăriți cum se mișcă punctul ``(\operatorname{tr} M, \det M)`` pe hartă (în dreapta) și cum se schimbă portretul de fază (în stînga). Liniile mov punctate sînt direcțiile proprii, atunci cînd valorile proprii sînt reale și distincte.

``a``: $(@bind a_m PlutoUI.Slider(-2.0:0.1:2.0, show_value=true, default=-0.3))

``b``: $(@bind b_m PlutoUI.Slider(-2.0:0.1:2.0, show_value=true, default=-1.0))

``c``: $(@bind c_m PlutoUI.Slider(-2.0:0.1:2.0, show_value=true, default=1.0))

``d``: $(@bind d_m PlutoUI.Slider(-2.0:0.1:2.0, show_value=true, default=0.0))
"""

# ╔═╡ 91537a83-d9dc-4d7d-8c65-72147c30a601
let
	M = [a_m b_m; c_m d_m]
	τ, Δ = tr(M), det(M)
	λ = eigvals(M)
	tip, stabil = tip_continuu(M)

	fig = Figure(size = (1250, 600))
	ax1 = Axis(fig[1, 1], title = "Portretul de fază: " * tip,
		subtitle = "valorile proprii: " * join(unique(fmtλ.(λ)), ",  "),
		xlabel = "x", ylabel = "y", aspect = 1, limits = (-3, 3, -3, 3))
	cimp!(ax1, M, 3, densitate = 0.8)
	if all(isreal, λ) && abs(λ[1] - λ[2]) > 1e-6
		V = real.(eigvecs(M))
		for k in 1:2
			lines!(ax1, [-6V[1, k], 6V[1, k]], [-6V[2, k], 6V[2, k]],
				color = :purple, linestyle = :dash, linewidth = 2)
		end
	end
	for φ in 0:45:315
		x0 = [2.5cosd(φ), 2.5sind(φ)]
		_, X = solutie(M, x0, 12; lim = 4)
		lines!(ax1, first.(X), last.(X), color = :crimson, linewidth = 2)
		scatter!(ax1, [x0[1]], [x0[2]], color = :crimson, markersize = 8)
	end
	echilibru!(ax1, 0, 0, stabil)

	ax2 = Axis(fig[1, 2], title = "Harta urmă–determinant",
		subtitle = @sprintf("tr M = %.2f,   det M = %.2f,   (tr M)² − 4 det M = %.2f", τ, Δ, τ^2 - 4Δ),
		xlabel = "tr M", ylabel = "det M", limits = (-4.5, 4.5, -8.5, 8.5))
	poly!(ax2, Rect2f(-4.5, 0, 4.5, 8.5), color = (:seagreen, 0.12))
	hlines!(ax2, 0, color = :black, linewidth = 1.5)
	vlines!(ax2, 0, color = :gray60)
	lines!(ax2, [0, 0], [0, 8.5], color = :purple, linewidth = 3)
	ts = range(-4.5, 4.5, length = 200)
	lines!(ax2, ts, ts .^ 2 ./ 4, color = :gray30, linewidth = 2)
	for (x, y, s) in [(0.0, -4.5, "punct șa"), (-3.3, 1.0, "nod\nstabil"), (3.3, 1.0, "nod\ninstabil"),
			(-1.6, 6.5, "spirală\nstabilă"), (1.6, 6.5, "spirală\ninstabilă")]
		text!(ax2, x, y, text = s, align = (:center, :center), fontsize = 16, color = :gray20)
	end
	text!(ax2, 0.0, 8.3, text = "centre", align = (:left, :top), color = :purple, fontsize = 14,
		offset = (6, -2))
	text!(ax2, 4.4, 4.84, text = "det M = (tr M)²/4", align = (:right, :bottom), fontsize = 13,
		color = :gray30, offset = (-16, 0))
	scatter!(ax2, [τ], [Δ], color = :crimson, markersize = 18, strokewidth = 1.5)
	fig
end

# ╔═╡ dfcb544f-9a66-415a-ac6b-0d635ef02699
md"""
**Încercați** (zona verde de pe hartă este cea a echilibrelor stabile):
* ``a = d = 0``, ``b = -1``, ``c = 1``: un **centru** (``\tau = 0``, ``\Delta = 1``, ``\lambda = \pm i``). Apoi ``a = d = 0.1``: centrul devine o **spirală instabilă**. Un centru este „fragil”: cea mai mică modificare a matricei îl transformă într-o spirală.
* ``a = d = 0``, ``b = c = 1``: un **punct șa** (``\Delta = -1``).
* ``b = c = 0``: o matrice diagonală, ca în secțiunea 1; direcțiile proprii sînt axele.
* ``a = -2``, ``b = 1``, ``c = -0.5``, ``d = 0``: un **nod stabil**. Micșorați ``c`` pînă la ``-1.5``: la ``c = -1`` punctul este pe parabolă (nod degenerat), apoi nodul devine **spirală**.

### 4.2. Timp discret: triunghiul de stabilitate
Pentru ``\mathbf{x}_{n+1} = M\mathbf{x}_n`` echilibrul ``\mathbf{0}`` este stabil dacă **toate** valorile proprii au modulul mai mic decît ``1`` și instabil dacă măcar una are modulul mai mare decît ``1``. Pentru o matrice ``2 \times 2`` și această condiție se citește din urmă și determinant (**condițiile lui Jury**):
```math
\lvert\det M\rvert < 1 \qquad \text{și} \qquad \lvert\operatorname{tr} M\rvert < 1 + \det M .
```
De unde vin? Dacă valorile proprii sînt complexe, ``\lvert\lambda\rvert^2 = \lambda\bar\lambda = \det M``, deci trebuie ca ``\det M < 1``. Dacă sînt reale, polinomul ``p(\lambda) = \lambda^2 - \tau\lambda + \Delta`` trebuie să aibă ambele rădăcini între ``-1`` și ``1``, deci ``p(1) = 1 - \tau + \Delta > 0`` și ``p(-1) = 1 + \tau + \Delta > 0``.

În planul ``(\operatorname{tr} M, \det M)`` regiunea de stabilitate este un **triunghi**. Fiecare latură corespunde altui mod de a pierde stabilitatea:
* latura din dreapta, ``\det M = \operatorname{tr} M - 1``: o valoare proprie trece prin ``\lambda = 1`` (populația trece de la declin la creștere);
* latura din stînga, ``\det M = -\operatorname{tr} M - 1``: o valoare proprie trece prin ``\lambda = -1``; în modelele neliniare aici apare **dublarea perioadei** (Cursul 4);
* latura de sus, ``\det M = 1``: două valori proprii complexe ajung pe cercul unitate (valuri de generații care nu se mai sting).

Pe hartă sînt marcate matricele din Cursul 7.
"""

# ╔═╡ cd13d466-bb62-4c01-aa6d-bccafbe071f6
let
	exemple = [
		("urs, an bun", [0.65 0.5; 0.25 0.9], (:left, :center), (10, 0)),
		("urs, an prost", [0.5 0.4; 0.1 0.8], (:right, :bottom), (-8, 6)),
		("urs cu braconaj (s = 0.6)", [0.65 0.5; 0.25 0.6], (:right, :top), (-8, -6)),
		("adulți cu viață scurtă", [0.1 1.4; 0.4 0.2], (:left, :center), (10, 0)),
		("Fibonacci", [0.0 1.0; 1.0 1.0], (:left, :center), (10, 0)),
		("rotație cu 90°", [0.0 -1.0; 1.0 0.0], (:center, :bottom), (0, 10)),
	]
	fig = Figure(size = (1000, 600))
	ax = Axis(fig[1, 1], title = "Triunghiul de stabilitate pentru xₙ₊₁ = M xₙ",
		subtitle = "în interior |λ₁| < 1 și |λ₂| < 1: echilibrul 0 este stabil; deasupra parabolei punctate valorile proprii sînt complexe",
		xlabel = "tr M", ylabel = "det M", limits = (-2.7, 2.7, -1.5, 1.5))
	poly!(ax, Point2f[(-2, 1), (2, 1), (0, -1)], color = (:seagreen, 0.15),
		strokecolor = :seagreen, strokewidth = 2)
	hlines!(ax, 0, color = :gray70)
	vlines!(ax, 0, color = :gray70)
	ts = range(-2.7, 2.7, length = 200)
	lines!(ax, ts, ts .^ 2 ./ 4, color = :gray50, linestyle = :dot, linewidth = 2)
	text!(ax, 1.55, 0.3, text = "λ = 1", color = :seagreen, rotation = π / 4, fontsize = 16,
		align = (:center, :top), offset = (6, -6))
	text!(ax, -1.55, 0.3, text = "λ = −1", color = :seagreen, rotation = -π / 4, fontsize = 16,
		align = (:center, :top), offset = (-6, -6))
	text!(ax, -1.2, 1.0, text = "λ complexe, |λ| = 1", color = :seagreen, fontsize = 16,
		align = (:center, :bottom), offset = (0, 4))
	for (nume, M, al, off) in exemple
		stabil = maximum(abs, eigvals(M)) < 1 - 1e-9
		scatter!(ax, [tr(M)], [det(M)], markersize = 14, strokewidth = 1.5,
			color = stabil ? :seagreen : :crimson)
		text!(ax, tr(M), det(M), text = nume, align = al, offset = off, fontsize = 14)
	end
	fig
end

# ╔═╡ 47a787d6-7cf5-4185-a80f-b30c18234ec1
md"""
**Ce observăm:** ursul într-un an bun (``\operatorname{tr} L = 1.55``, ``\det L = 0.46``) este în afara triunghiului, dincolo de latura ``\lambda = 1``: populația crește (``\lambda_1 = 1.15``). Anul prost și modelul cu adulți cu viață scurtă sînt în interior: declin. Modelul ursului cu braconaj (Exercițiul 2 din Cursul 7) este chiar lîngă latura ``\lambda = 1``, cu ``\lambda_1 \approx 0.979``. Iepurii lui Fibonacci (``\lambda_1 \approx 1.618``) sînt în afara triunghiului, iar rotația cu ``90^\circ`` este chiar pe latura de sus.

### ✅ Verificare rapidă
În modelul ursului ``L = \begin{pmatrix} 0.65 & 0.5 \\ 0.25 & s \end{pmatrix}``, ``s`` este supraviețuirea adulților. Folosind condițiile lui Jury, găsiți valorile lui ``s \in [0, 1]`` pentru care populația este în declin.
"""

# ╔═╡ 00f80bb1-7bee-4357-a58b-dfdc7205b88e
hint(md"``\operatorname{tr} L = 0.65 + s`` și ``\det L = 0.65\,s - 0.125``. Pentru ``s \in [0, 1]`` condițiile ``\lvert\det L\rvert < 1`` și ``-\operatorname{tr} L < 1 + \det L`` sînt adevărate. Rămîne ``0.65 + s < 0.875 + 0.65\,s``, adică ``0.35\,s < 0.225`` și ``s < 0.643``: același prag ca în Cursurile 5 și 7, obținut acum fără să calculăm valorile proprii.")

# ╔═╡ fdfe56dd-b9bf-47e0-b96e-f1993bee8ee0
md"""
## 🏝️ 5. Aplicație: habitate-sursă și habitate-pierdere
Ecologul H. R. Pulliam (1988) a atras atenția asupra unei situații frecvente: o specie ocupă atît habitate **bune**, în care natalitatea depășește mortalitatea (**surse**), cît și habitate **proaste**, în care populația nu s-ar putea menține singură (**habitate-pierdere**, în engleză *sinks*), iar indivizii se mută între ele. De exemplu, păsări care cuibăresc atît în interiorul pădurii, cît și la marginea ei, unde prădătorii distrug o mare parte dintre cuiburi.

Cu densitățile ``x`` (în sursă) și ``y`` (în habitatul-pierdere), ratele nete de creștere ``r_1 > 0`` și ``r_2 < 0`` și rata de migrație ``m`` (ca în secțiunea 2.2):
```math
\begin{aligned}
x' &= r_1 x + m\,(y - x) \\
y' &= r_2 y + m\,(x - y)
\end{aligned}
\qquad\Longrightarrow\qquad
M = \begin{pmatrix} r_1 - m & m \\ m & r_2 - m \end{pmatrix} .
```
Modelul este liniar, deci descrie o populație mică, departe de capacitatea de suport. Întrebarea este dacă o astfel de populație **se poate instala** (echilibrul ``\mathbf{0}`` este instabil, deci populația crește) sau **dispare** (``\mathbf{0}`` este stabil). Pentru o populație, un echilibru ``0`` instabil este vestea bună!

Harta urmă–determinant răspunde imediat. Pentru ``r_1 = 0.5`` și ``r_2 = -1``:
```math
\operatorname{tr} M = r_1 + r_2 - 2m = -0.5 - 2m < 0, \qquad
\det M = (r_1 - m)(r_2 - m) - m^2 = r_1 r_2 - m\,(r_1 + r_2) = -0.5 + 0.5\,m .
```
Urma este mereu negativă, deci totul depinde de semnul determinantului:
* ``m < 1``: ``\det M < 0``, **punct șa**: populația crește de-a lungul direcției proprii dominante;
* ``m > 1``: ``\det M > 0``, **nod stabil** (matricea este simetrică, deci valorile proprii sînt reale): populația **dispare**.

### 🎛️ Experimentați
Populația pornește cu densitatea ``1`` în habitatul-sursă și ``0`` în habitatul-pierdere.

Rata de migrație ``m``: $(@bind m_mig PlutoUI.Slider(0.0:0.05:2.0, show_value=true, default=0.5))
"""

# ╔═╡ dddcb413-bab4-4a1d-a3fd-f1bb2f6ad2b3
let
	r₁, r₂ = 0.5, -1.0
	matrice(m) = [r₁-m m; m r₂-m]
	λmax(m) = maximum(eigvals(Symmetric(matrice(m))))
	M = matrice(m_mig)
	λ₁ = λmax(m_mig)
	v = eigen(Symmetric(M)).vectors[:, end]
	v = v ./ sum(v)                         # distribuția stabilă între cele două habitate

	fig = Figure(size = (1250, 480))
	ms = range(0, 2, length = 200)
	ax1 = Axis(fig[1, 1], title = "Rata de creștere λ₁ (cea mai mare valoare proprie)",
		subtitle = λ₁ > 0 ? "λ₁ > 0: populația se instalează (0 este punct șa)" :
			"λ₁ < 0: populația dispare (0 este nod stabil)",
		xlabel = "Rata de migrație m", ylabel = "λ₁")
	hlines!(ax1, 0, color = :black, linestyle = :dash)
	vlines!(ax1, 1, color = :gray60, linestyle = :dot)
	lines!(ax1, ms, λmax.(ms), color = :royalblue, linewidth = 3)
	scatter!(ax1, [m_mig], [λ₁], color = λ₁ > 0 ? :seagreen : :crimson, markersize = 18,
		strokewidth = 1.5)

	ts, X = solutie(M, [1.0, 0.0], 30)
	x, y = first.(X), last.(X)
	ax2 = Axis(fig[1, 2], title = "Densitățile în timp (scară logaritmică)",
		subtitle = @sprintf("λ₁ = %.3f;  distribuția stabilă: %.0f%% în sursă, %.0f%% în habitatul-pierdere",
			λ₁, 100v[1], 100v[2]),
		xlabel = "Timp (t)", ylabel = "Densitate", yscale = log10)
	lines!(ax2, ts, x .+ y, color = :black, linewidth = 3, label = "total x + y")
	lines!(ax2, ts, x, color = :seagreen, linewidth = 2, label = "sursa x")
	if m_mig > 0
		k = ts .>= 0.5                      # y(0) = 0 nu se poate desena pe scara logaritmică
		lines!(ax2, ts[k], y[k], color = :darkorange, linewidth = 2, label = "habitatul-pierdere y")
	end
	axislegend(ax2, position = λ₁ > 0 ? :rb : :rt)
	fig
end

# ╔═╡ 5048dee9-820e-4461-b495-6fdc7f68523a
md"""
### 🤔 Ce am observat?
* Fără migrație (``m = 0``) sursa crește cu rata ``0.5``. Cu cît migrația este mai intensă, cu atît rata de creștere ``\lambda_1`` este mai mică: indivizii care pleacă din sursă mor în habitatul prost. Peste pragul ``m = 1`` **migrația duce la dispariția populației**, deși habitatul bun, singur, ar susține-o.
* Chiar și atunci cînd populația crește, o parte importantă din ea trăiește în habitatul-pierdere: vectorul propriu dominant are ambele componente pozitive. Un habitat în care observăm mulți indivizi **nu este neapărat un habitat bun**: populația de acolo poate fi întreținută de imigranți. Pentru conservare contează **calitatea** habitatelor, nu doar numărul de indivizi observați în ele.
* Pe scara logaritmică, după un scurt regim tranzitoriu, curbele devin drepte paralele cu panta ``\lambda_1``: toate densitățile cresc (sau scad) ca ``e^{\lambda_1 t}``.
* Matematic, pragul ``m = 1`` este punctul în care ``\det M = 0``: o valoare proprie trece prin ``0``.

### ✅ Verificare rapidă
Arătați că, dacă habitatul prost este doar puțin prost (``r_1 + r_2 > 0``), populația se instalează **oricare** ar fi rata de migrație ``m``. Ce prag al migrației găsiți în general, cînd ``r_1 + r_2 < 0``?
"""

# ╔═╡ 994c0d83-5061-4507-9614-4da85806dc42
hint(md"``\det M = r_1 r_2 - m\,(r_1 + r_2)``. Cum ``r_1 r_2 < 0``, pentru ``r_1 + r_2 > 0`` avem ``\det M < 0`` pentru orice ``m \ge 0``: întotdeauna punct șa, deci populația crește. Pentru ``r_1 + r_2 < 0`` avem și ``\operatorname{tr} M < 0``, iar ``\det M > 0`` (populația dispare) exact cînd ``m > m^* = \dfrac{r_1 r_2}{r_1 + r_2}``. Pentru ``r_1 = 0.5``, ``r_2 = -1``: ``m^* = \dfrac{-0.5}{-0.5} = 1``.")

# ╔═╡ b380b0fa-da65-49e4-b97e-0ee81b642b8b
md"""
## 📝 6. Recapitulare și exerciții

### 🧠 Recapitulare
- 🧩 Un sistem liniar se **decuplează** în baza vectorilor proprii: în timp discret ``\mathbf{x}_n = c_1\lambda_1^n\mathbf{v}_1 + c_2\lambda_2^n\mathbf{v}_2``, în timp continuu ``\mathbf{x}(t) = c_1e^{\lambda_1 t}\mathbf{v}_1 + c_2e^{\lambda_2 t}\mathbf{v}_2``.
- ⚖️ **Stabilitate:** în timp discret toate valorile proprii au ``\lvert\lambda\rvert < 1``, în timp continuu toate au ``\operatorname{Re}\lambda < 0``. Legătura dintre cele două: ``\lvert e^{\lambda}\rvert = e^{\operatorname{Re}\lambda}``.
- 🌀 Valorile proprii **complexe** produc rotații: partea imaginară ``\beta`` (în timp discret, argumentul ``\theta``) dă frecvența oscilațiilor, iar partea reală ``\alpha`` (în timp discret, modulul ``r``) dă creșterea sau atenuarea amplitudinii.
- 🗺️ Pentru o matrice ``2 \times 2`` tipul echilibrului se citește din ``\operatorname{tr} M`` și ``\det M``. În timp continuu: stabil ``\iff \operatorname{tr} M < 0`` și ``\det M > 0``. În timp discret: stabil ``\iff \lvert\det M\rvert < 1`` și ``\lvert\operatorname{tr} M\rvert < 1 + \det M``.
- 🏝️ Migrația spre habitate proaste poate duce la dispariția unei populații pe care habitatul bun, singur, ar susține-o.
- 🔭 În Cursul 9 vom aplica aceste criterii **sistemelor neliniare**, în vecinătatea fiecărui echilibru (liniarizarea).

| Tipul echilibrului | Timp continuu: ``\mathbf{x}' = M\mathbf{x}`` | Timp discret: ``\mathbf{x}_{n+1} = M\mathbf{x}_n`` |
| :--- | :--- | :--- |
| nod stabil | ``\lambda_{1,2}`` reale, ``< 0`` | ``\lambda_{1,2}`` reale, ``\lvert\lambda_{1,2}\rvert < 1`` |
| nod instabil | ``\lambda_{1,2}`` reale, ``> 0`` | ``\lambda_{1,2}`` reale, ``\lvert\lambda_{1,2}\rvert > 1`` |
| punct șa | ``\lambda_1 < 0 < \lambda_2`` | ``\lvert\lambda_1\rvert < 1 < \lvert\lambda_2\rvert`` |
| spirală stabilă | ``\alpha \pm i\beta``, ``\alpha < 0`` | ``r\,e^{\pm i\theta}``, ``r < 1`` |
| spirală instabilă | ``\alpha \pm i\beta``, ``\alpha > 0`` | ``r\,e^{\pm i\theta}``, ``r > 1`` |
| centru | ``\pm i\beta`` | ``r\,e^{\pm i\theta}``, ``r = 1`` |
| schimbarea semnului la fiecare pas | imposibilă | ``\lambda`` reală, negativă |

---
### ✍️ Exerciții
**Exercițiul 1 (clasificare).** Pentru fiecare sistem ``\mathbf{x}' = M\mathbf{x}`` găsiți tipul echilibrului ``(0, 0)`` folosind doar urma și determinantul, apoi calculați valorile proprii și verificați cu codul de mai jos:
```math
\text{a)}\ \begin{pmatrix} -1 & 2 \\ 0 & -3 \end{pmatrix} \qquad
\text{b)}\ \begin{pmatrix} 1 & -5 \\ 1 & -1 \end{pmatrix} \qquad
\text{c)}\ \begin{pmatrix} 1 & 3 \\ 1 & -1 \end{pmatrix} \qquad
\text{d)}\ \begin{pmatrix} -1 & -4 \\ 1 & -1 \end{pmatrix}
```
Pentru sistemul b) calculați perioada oscilațiilor.
"""

# ╔═╡ 4c96005b-0003-4ebf-a7b0-a091701566e3
# EXERCIȚIUL 1: schimbați matricea și rulați
let
	M = [1 -5; 1 -1]
	(urma = tr(M), determinant = det(M), valori_proprii = eigvals(M), tip = tip_continuu(M)[1])
end

# ╔═╡ ce44f0e7-0b9f-4cf1-9fbc-187b20911145
hint(md"a) ``\tau = -4``, ``\Delta = 3``, ``\tau^2 - 4\Delta = 4 > 0``: nod stabil, cu ``\lambda = -1`` și ``\lambda = -3`` (matricea este triunghiulară, deci valorile proprii sînt pe diagonală). b) ``\tau = 0``, ``\Delta = 4``: centru, ``\lambda = \pm 2i``, perioada ``2\pi/2 = \pi \approx 3.14``. c) ``\Delta = -4 < 0``: punct șa, ``\lambda = \pm 2``. d) ``\tau = -2``, ``\Delta = 5``, ``\tau^2 - 4\Delta = -16 < 0``: spirală stabilă, ``\lambda = -1 \pm 2i``.")

# ╔═╡ 05e3bf1c-fe3a-44cc-9260-ab26c299fac8
md"""
**Exercițiul 2 (discret sau continuu?).**

a) Pentru ``M = \begin{pmatrix} 0.5 & 0 \\ 0 & -0.8 \end{pmatrix}`` stabiliți tipul echilibrului ``\mathbf{0}`` pentru ``\mathbf{x}_{n+1} = M\mathbf{x}_n`` și pentru ``\mathbf{x}' = M\mathbf{x}``.

b) De ce o valoare proprie reală negativă (de exemplu ``\lambda = -0.5``) produce oscilații într-un model discret cu o singură variabilă, dar nu și într-un model continuu cu o singură variabilă?

c) Matricea ``2 \times 2`` a unui model continuu are valorile proprii ``-0.1 \pm 2i``, iar matricea unui model discret are valorile proprii ``0.6 \pm 0.9i``. Sînt echilibrele stabile?
"""

# ╔═╡ b7a9a46d-66e9-4cf7-8066-c5cd4b19a624
hint(md"a) Discret: ``\lvert 0.5\rvert < 1`` și ``\lvert -0.8\rvert < 1``: nod stabil (cu schimbarea semnului pe axa ``Oy``). Continuu: ``-0.8 < 0 < 0.5``: punct șa, instabil. b) ``\lambda^n`` își schimbă semnul la fiecare pas cînd ``\lambda < 0``, dar ``e^{\lambda t} > 0`` pentru orice ``t``: soluția continuă nu poate trece prin ``0``. c) Modelul continuu: ``\operatorname{Re}\lambda = -0.1 < 0``, spirală stabilă. Modelul discret: ``\lvert\lambda\rvert = \sqrt{0.36 + 0.81} = \sqrt{1.17} \approx 1.08 > 1``, spirală instabilă, deși partea reală este mai mică decît ``1``: în timp discret contează **modulul**, nu partea reală.")

# ╔═╡ ad8784d7-0728-4740-a404-482ff390f524
md"""
**Exercițiul 3 (amortizarea critică).** Pentru arcul cu frecare din secțiunea 3:

a) Verificați că pentru ``c = 2`` funcția ``x(t) = (A + B\,t)\,e^{-t}`` satisface ``x'' = -x - 2x'`` (sistemul ``x' = v``, ``v' = -x - 2v`` scris ca o singură ecuație).

b) Viteza cu care arcul revine în repaus este dată de cea mai mare parte reală a valorilor proprii, ``\sigma(c) = \max \operatorname{Re}\lambda``. Arătați că ``\sigma(c) = -c/2`` pentru ``0 < c \le 2`` și ``\sigma(c) = \dfrac{-c + \sqrt{c^2 - 4}}{2}`` pentru ``c > 2``. Pentru ce ``c`` revenirea este cea mai rapidă? Calculați ``\sigma(4)`` și interpretați.
"""

# ╔═╡ 82bba4bb-68ea-4ba2-af09-3d7ebf5d098e
hint(md"a) ``x' = (B - A - Bt)\,e^{-t}`` și ``x'' = (A - 2B + Bt)\,e^{-t}``, deci ``x'' + 2x' + x = (A - 2B + Bt + 2B - 2A - 2Bt + A + Bt)\,e^{-t} = 0``. b) Pentru ``0 < c \le 2`` valorile proprii sînt complexe (sau rădăcina dublă ``-1``), cu partea reală ``-c/2``, care scade cînd ``c`` crește. Pentru ``c > 2``, ``\sigma(c) = \frac{-c + \sqrt{c^2 - 4}}{2} = \frac{-2}{c + \sqrt{c^2 - 4}}``, care **crește** spre ``0`` cînd ``c`` crește. Minimul lui ``\sigma`` este ``-1``, atins pentru ``c = 2``. ``\sigma(4) = -2 + \sqrt{3} \approx -0.27``: o frecare prea mare face revenirea **lentă**, arcul se mișcă greu, ca prin miere.")

# ╔═╡ bea28eac-e904-43e8-93ae-72a9c4f365be
md"""
**Exercițiul 4 (un pesticid într-un lac).** Un pesticid ajunge într-un lac. Fie ``W`` cantitatea dizolvată în apă și ``S`` cantitatea din sediment. În fiecare zi, o fracțiune ``d = 0.1`` din pesticidul din apă se degradează, o fracțiune ``s = 0.3`` se depune în sediment, iar o fracțiune ``r = 0.05`` din pesticidul din sediment revine în apă:
```math
W' = -(d + s)\,W + r\,S, \qquad S' = s\,W - r\,S .
```
a) Arătați că ``\operatorname{tr} M < 0`` și ``\det M = d\,r > 0``, deci pesticidul dispare în cele din urmă.

b) Rulați codul de mai jos și interpretați cele două valori proprii. În cît timp se înjumătățește cantitatea de pesticid, pe termen lung? Comparați cu ``\ln 2 / d \approx 7`` zile, timpul de înjumătățire în absența sedimentului.

c) Ce se întîmplă dacă ``d = 0``?
"""

# ╔═╡ 83c170da-d19f-4d23-8e5d-48d3e6192ed1
# EXERCIȚIUL 4: modificați ratele și rulați
let
	d, s, r = 0.1, 0.3, 0.05      # rate pe zi: degradare, depunere în sediment, revenire în apă
	M = [-(d + s) r; s -r]
	λ = eigvals(M)
	(valori_proprii = λ, timpi_de_injumatatire_zile = log(2) ./ abs.(λ))
end

# ╔═╡ d63b7df4-2186-4d65-b8d8-563f548f7e77
hint(md"a) ``\operatorname{tr} M = -(d + s + r) < 0`` și ``\det M = (d + s)\,r - r\,s = d\,r > 0``; în plus ``\tau^2 - 4\Delta = (d + s + r)^2 - 4dr > 0``, deci echilibrul este un nod stabil. b) ``\lambda_1 \approx -0.011`` și ``\lambda_2 \approx -0.439``. Faza rapidă (``\lambda_2``, cîteva zile): pesticidul se depune în sediment. Faza lentă (``\lambda_1``): timpul de înjumătățire este ``\ln 2/0.0114 \approx 61`` de zile, de aproape ``9`` ori mai lung decît fără sediment. Sedimentul este un **rezervor** care eliberează treptat pesticidul înapoi în apă. c) Pentru ``d = 0``, ``\det M = 0``, deci o valoare proprie este ``0``: cantitatea totală rămîne constantă, ``(W + S)' = -d\,W = 0``. Pesticidul doar se redistribuie între apă și sediment și nu dispare niciodată.")

# ╔═╡ 125df2db-bd45-43fe-bd73-5eb5a86fc01a
md"""
**Exercițiul 5 (valurile de generații din Cursul 7).** Specia iteropară ``P`` din Cursul 7 are valorile proprii ``1`` și ``-\tfrac12 \pm \tfrac12 i``.

a) Calculați modulul ``r`` și argumentul ``\theta`` ale valorilor proprii complexe.

b) După cîți ani amplitudinea valurilor de generații scade sub ``1\%`` din valoarea inițială?

c) Pentru specia semelpară ``S`` valorile proprii complexe sînt ``-\tfrac12 \pm \tfrac{\sqrt3}{2} i``. De ce valurile nu se sting?
"""

# ╔═╡ cad40d6f-62c5-4816-8e47-2e38f7897ff5
hint(md"a) ``r = \sqrt{1/4 + 1/4} = \sqrt2/2 \approx 0.707``; punctul ``(-\tfrac12, \tfrac12)`` este pe bisectoarea cadranului al doilea, deci ``\theta = 135^\circ``. b) Cum ``\lambda_1 = 1``, amplitudinea relativă a valurilor este ``r^n``, iar ``r^n < 0.01 \iff n > \dfrac{\ln 100}{\ln(1/r)} = \dfrac{4.61}{0.347} \approx 13.3``: după ``14`` ani. c) ``r = \sqrt{1/4 + 3/4} = 1`` și ``\theta = 120^\circ``: o rotație pură cu ``120^\circ`` pe an, fără atenuare, deci un ciclu de perioadă ``360^\circ/120^\circ = 3`` ani, la fel de puternic ca termenul dominant ``\lambda_1 = 1``.")

# ╔═╡ Cell order:
# ╟─a1b2c3d4-0000-4a00-8000-000000000000
# ╟─a1b2c3d4-0000-4a00-8000-000000000001
# ╟─a777496a-b080-4bb3-b9e6-0d6d2489dd5c
# ╟─a1b2c3d4-0001-4a00-8000-000000000001
# ╟─26fdb0db-1b37-4660-8912-fb3382a82ad5
# ╟─bf0fa9ee-0444-470d-8dab-c008b52ea412
# ╟─6c344f5e-bb21-4950-8fe0-b85aabfae3b8
# ╟─79ad03e6-6e9c-4a05-96bd-398da77fcae3
# ╟─75924dbc-5837-4f7b-bd1e-14268370cc94
# ╟─5006f2a9-4eb9-413c-8070-99bc0cba9346
# ╟─ead8bfb8-7b41-4c30-a0ef-1e73b586885a
# ╟─f42d346a-dbb8-4415-941f-54adb4666bbb
# ╟─60a9d942-25ff-47c3-beed-60a83989a582
# ╟─67d2ae9d-8e79-4e4a-87ae-c813630a6048
# ╟─607c13ee-571a-4077-9ef4-e105228a8785
# ╟─14ad8012-b881-46f7-b9c3-634dcc4797ae
# ╟─24ac0f68-1f1f-42ca-843b-a60a04de68d7
# ╟─78b1ff52-97c0-4c6f-8c59-7041cdcd4609
# ╟─12c1b371-c98d-4fc8-91e7-8e8af600954a
# ╟─ba807d81-6808-4ed2-9891-d7a6af295600
# ╟─bf73be03-97d4-4dff-b83e-babe47c2c2dd
# ╟─91537a83-d9dc-4d7d-8c65-72147c30a601
# ╟─dfcb544f-9a66-415a-ac6b-0d635ef02699
# ╟─cd13d466-bb62-4c01-aa6d-bccafbe071f6
# ╟─47a787d6-7cf5-4185-a80f-b30c18234ec1
# ╟─00f80bb1-7bee-4357-a58b-dfdc7205b88e
# ╟─fdfe56dd-b9bf-47e0-b96e-f1993bee8ee0
# ╟─dddcb413-bab4-4a1d-a3fd-f1bb2f6ad2b3
# ╟─5048dee9-820e-4461-b495-6fdc7f68523a
# ╟─994c0d83-5061-4507-9614-4da85806dc42
# ╟─b380b0fa-da65-49e4-b97e-0ee81b642b8b
# ╠═4c96005b-0003-4ebf-a7b0-a091701566e3
# ╟─ce44f0e7-0b9f-4cf1-9fbc-187b20911145
# ╟─05e3bf1c-fe3a-44cc-9260-ab26c299fac8
# ╟─b7a9a46d-66e9-4cf7-8066-c5cd4b19a624
# ╟─ad8784d7-0728-4740-a404-482ff390f524
# ╟─82bba4bb-68ea-4ba2-af09-3d7ebf5d098e
# ╟─bea28eac-e904-43e8-93ae-72a9c4f365be
# ╠═83c170da-d19f-4d23-8e5d-48d3e6192ed1
# ╟─d63b7df4-2186-4d65-b8d8-563f548f7e77
# ╟─125df2db-bd45-43fe-bd73-5eb5a86fc01a
# ╟─cad40d6f-62c5-4816-8e47-2e38f7897ff5
