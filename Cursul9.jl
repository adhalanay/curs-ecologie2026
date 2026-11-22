### A Pluto.jl notebook ###
# v1.0.4

#> [frontmatter]
#> title = "Cursul IX"
#> description = "Liniarizarea sistemelor neliniare și stabilitatea locală"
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

# ╔═╡ c81c6216-4e23-46c4-b9b6-58d4e62fc7e3
begin
	# un pas al metodei Runge–Kutta de ordinul 4 pentru u' = F(u) (Cursul 5)
	function rk4(F, u, h)
		k1 = F(u)
		k2 = F(u .+ h / 2 .* k1)
		k3 = F(u .+ h / 2 .* k2)
		k4 = F(u .+ h .* k3)
		u .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
	end

	# soluția sistemului u' = F(u) pe [0, T] (înapoi în timp dacă T < 0), de exemplu
	# t, (X, Y) = solutie(F, (1, 0), 20); ne oprim dacă soluția iese din pătratul [-lim, lim]²
	function solutie(F, u0, T; h = 0.01, lim = Inf)
		u = float.(Tuple(u0))
		t, U = [0.0], [u]
		for k in 1:round(Int, abs(T) / h)
			u = rk4(F, u, sign(T) * h)
			(all(isfinite, u) && maximum(abs, u) <= lim) || break
			push!(t, k * h); push!(U, u)
		end
		t, [getindex.(U, i) for i in eachindex(u)]
	end

	# stările u₀, u₁, …, uₙ ale sistemului discret u_{n+1} = f(u_n)
	function iteratii(f, u0, n)
		U = [float.(Tuple(u0))]
		for _ in 1:n
			push!(U, f(U[end]))
		end
		U
	end

	# matricea Jacobiană a lui F în punctul x, aproximată prin diferențe centrale:
	# coloana j este (F(x + h eⱼ) − F(x − h eⱼ)) / 2h ≈ ∂F/∂xⱼ
	function jacobiana(F, x; h = 1e-6)
		n = length(x)
		J = zeros(n, n)
		for j in 1:n
			e = [i == j ? h : 0.0 for i in 1:n]
			J[:, j] = (collect(F(x .+ e)) .- collect(F(x .- e))) ./ (2h)
		end
		J
	end

	# cîmpul de vectori, desenat prin linii de curent (mai închise unde mișcarea este mai rapidă)
	cimp!(ax, F, xr, yr; densitate = 1.0) = streamplot!(ax, p -> Point2f(F(p)...),
		xr[1] .. xr[2], yr[1] .. yr[2], colormap = [:gray85, :gray35],
		linewidth = 1, arrow_size = 9, density = densitate)

	# punct de echilibru: negru dacă este stabil, alb dacă este instabil, gri în cazurile limită
	echilibru!(ax, x, y, stabil) = scatter!(ax, [x], [y], markersize = 16,
		strokewidth = 2.5, strokecolor = :black,
		color = isnothing(stabil) ? :gray60 : stabil ? :black : :white)

	# tipul echilibrului (0, 0) al sistemului u' = M u, citit din urmă și determinant
	# (Cursul 8); al doilea rezultat: true = stabil, false = instabil, nothing = caz limită
	function tip_continuu(M; ε = 1e-9)
		τ, Δ = tr(M), det(M)
		Δ < -ε && return "punct șa", false
		abs(Δ) <= ε && return "caz degenerat (det J = 0)", nothing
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
# 🔍 Cursul 9 — Liniarizarea sistemelor neliniare și stabilitatea locală
"""

# ╔═╡ aae349b8-26c8-4c42-8cb8-fa611ddeaf3c
md"""
## 🎯 Obiectivele lecției
1. Să aproximăm o funcție de două variabile prin **planul tangent** și un cîmp de vectori prin **matricea Jacobiană**.
2. Să reducem studiul unui echilibru al unui sistem neliniar la sistemul liniar ``\mathbf{u}' = J\,\mathbf{u}`` din Cursul 8 și să enunțăm **teorema de stabilitate prin liniarizare** și **teorema Hartman–Grobman**.
3. Să confirmăm prin calcul ce am văzut pe desen în Cursurile 5 și 6: competiția căprioare–elani și clarinetul lui Rayleigh.
4. Să recunoaștem cazurile în care liniarizarea **nu decide** (valori proprii nule sau pur imaginare) și legătura lor cu **stabilitatea structurală** și cu **bifurcațiile**.
5. Să aplicăm aceeași metodă **sistemelor discrete neliniare**: modelul gazdă–parazitoid Nicholson–Bailey.
"""

# ╔═╡ 4868dbec-dd0c-4f40-b0af-cb71ca9dc698
md"""
## 🔁 0. Ce știm deja
* **Cursul 2:** derivata dă cea mai bună aproximare liniară a unei funcții: lîngă ``x_0``, ``f(x) \approx f(x_0) + f'(x_0)\,(x - x_0)`` (ecuația tangentei).
* **Cursurile 3 și 4:** pentru o singură variabilă, abaterea ``u = x - x^*`` de la un echilibru satisface aproximativ ``u' = f'(x^*)\,u``, respectiv ``u_{n+1} = f'(x^*)\,u_n``. Echilibrul este stabil dacă ``f'(x^*) < 0`` în timp continuu, respectiv ``\lvert f'(x^*)\rvert < 1`` în timp discret. În cazul de graniță criteriul **nu decide**: ``x' = -x^3`` și ``x' = x^3`` au ambele ``f'(0) = 0``, dar ``0`` este stabil pentru prima și instabil pentru a doua.
* **Cursul 5:** echilibrele din plan sînt noduri, puncte șa, spirale sau centre; tipul l-am recunoscut **din desen**. În modelul de competiție căprioare–elani
```math
D' = D\,(3 - D - \alpha M), \qquad M' = M\,(2 - M - \beta D)
```
am prezis rezultatul competiției cu null-clinele și cu **criteriul invaziei**; pentru ``\alpha > 3/2`` și ``\beta > 2/3`` am găsit **bistabilitate**. Echilibrul ``(1, 1)`` al rîșilor și iepurilor arăta ca un **centru**.
* **Cursul 6:** am argumentat că lîngă echilibru clarinetul ``x' = v``, ``v' = -x + \mu v - v^3`` se comportă ca arcul cu frecare ``c = -\mu``, pentru că ``v^3`` este neglijabil, și am anunțat că bifurcația Hopf se recunoaște din valorile proprii. Am întîlnit și bifurcațiile **transcritică** și **șa-nod**.
* **Cursul 8:** echilibrul ``\mathbf{0}`` al lui ``\mathbf{x}' = M\mathbf{x}`` este stabil dacă toate valorile proprii au ``\operatorname{Re}\lambda < 0`` (pentru ``2 \times 2``: ``\operatorname{tr} M < 0`` și ``\det M > 0``), iar al lui ``\mathbf{x}_{n+1} = M\mathbf{x}_n`` dacă toate au ``\lvert\lambda\rvert < 1`` (triunghiul de stabilitate). Tipul echilibrului se citește pe **harta urmă–determinant**.

**Două întrebări pentru azi:**
1. 🔍 Aproape toate modelele din ecologie sînt **neliniare**. Cum folosim pentru ele criteriile din Cursul 8?
2. ⚠️ Cînd ne poate înșela aproximarea liniară?
"""

# ╔═╡ a1b2c3d4-0002-4a00-8000-000000000002
md"""
## 📐 1. Aproximarea liniară în mai multe dimensiuni
Ideea lecției este cea din Cursurile 2–4: în vecinătatea unui punct înlocuim o funcție complicată cu una **liniară**, pe care știm să o studiem.

### 1.1. Reamintire: o singură variabilă
Pentru ``y = f(x)``, notînd ``\Delta x = x - x_0`` și ``\Delta f = f(x) - f(x_0)``, ecuația tangentei se scrie
```math
\Delta f \approx f'(x_0)\,\Delta x .
```
Derivata ``f'(x_0)`` este un **factor de scalare**: spune cu cît se înmulțește o mică perturbație ``\Delta x``. Într-un echilibru, acest factor decide dacă perturbațiile se sting sau cresc.

### 1.2. Funcții de două variabile: planul tangent
Graficul unei funcții ``z = f(x, y)`` este o **suprafață**. Pentru a o aproxima într-un punct ``(x_0, y_0)`` nu mai ajunge o singură pantă: avem nevoie de pantele pe ambele direcții, adică de **derivatele parțiale**:
* ``\dfrac{\partial f}{\partial x}``: cît de repede se schimbă ``f`` cînd ne mișcăm doar pe direcția ``x`` (``y`` rămîne constant);
* ``\dfrac{\partial f}{\partial y}``: cît de repede se schimbă ``f`` cînd ne mișcăm doar pe direcția ``y`` (``x`` rămîne constant).

Derivatele parțiale se calculează cu regulile obișnuite, considerînd cealaltă variabilă o constantă. Aproximarea liniară (ecuația **planului tangent**) este
```math
\Delta z \approx \frac{\partial f}{\partial x}(x_0, y_0)\,\Delta x + \frac{\partial f}{\partial y}(x_0, y_0)\,\Delta y .
```
*Exemplu:* pentru ``f(x, y) = 5 - x^2 - y^2`` avem ``\partial f/\partial x = -2x`` și ``\partial f/\partial y = -2y``. În punctul ``(1, 1)``, unde ``f = 3``, planul tangent este ``z = 3 - 2(x - 1) - 2(y - 1) = 7 - 2x - 2y``.
"""

# ╔═╡ 65f55b39-d3d6-49ae-9ce2-b541c90d064d
let
	f(x, y) = 5 - x^2 - y^2                  # suprafața (un paraboloid)
	x0, y0 = 1.0, 1.0                        # punctul de contact, z0 = f(1, 1) = 3
	plan_tangent(x, y) = 7 - 2x - 2y         # z = 3 − 2(x − 1) − 2(y − 1)

	xs = LinRange(-2, 2, 60)
	ys = LinRange(-2, 2, 60)
	decupat(z) = -4 <= z <= 8 ? z : NaN       # desenăm planul doar în cutia figurii

	fig = Figure(size = (800, 600))
	ax = Axis3(fig[1, 1], title = "Aproximarea liniară în 2D: planul tangent",
		xlabel = "x", ylabel = "y", zlabel = "z = f(x, y)", aspect = (1, 1, 0.8),
		limits = (-2, 2, -2, 2, -4, 8), azimuth = 1.2π)
	surface!(ax, xs, ys, [f(x, y) for x in xs, y in ys], colormap = :viridis, alpha = 0.7,
		label = "suprafața z = 5 − x² − y²")
	surface!(ax, xs, ys, [decupat(plan_tangent(x, y)) for x in xs, y in ys], color = :red, alpha = 0.5,
		label = "planul tangent z = 7 − 2x − 2y")
	scatter!(ax, [x0], [y0], [f(x0, y0)], markersize = 15, color = :black,
		label = "punctul de contact (1, 1, 3)")
	axislegend(ax, position = :lt)
	fig
end

# ╔═╡ 183bb2b5-fb19-4887-a535-409b441f2936
md"""
**Ce observăm:** foarte aproape de punctul negru, planul roșu și suprafața sînt practic imposibil de deosebit. Cu cît ne îndepărtăm de punctul de contact, cu atît aproximarea este mai proastă: aproximarea liniară este **locală**.

### 1.3. Cîmpuri de vectori și matricea Jacobiană
Un sistem cu două variabile este dat de un cîmp de vectori ``\mathbf{F}(x, y) = \big(f(x, y),\ g(x, y)\big)`` (Cursul 5). Avem acum **două** funcții de cîte două variabile, deci scriem planul tangent pentru fiecare:
```math
\begin{aligned}
\Delta f &\approx \frac{\partial f}{\partial x}\,\Delta x + \frac{\partial f}{\partial y}\,\Delta y \\
\Delta g &\approx \frac{\partial g}{\partial x}\,\Delta x + \frac{\partial g}{\partial y}\,\Delta y .
\end{aligned}
```
Cu notațiile din Cursul 7, este o aplicație liniară, deci o putem scrie cu o matrice, **matricea Jacobiană** ``J``:
```math
\begin{pmatrix} \Delta f \\ \Delta g \end{pmatrix} \approx
\underbrace{\begin{pmatrix} \dfrac{\partial f}{\partial x} & \dfrac{\partial f}{\partial y} \\[2mm] \dfrac{\partial g}{\partial x} & \dfrac{\partial g}{\partial y} \end{pmatrix}}_{J(x_0,\,y_0)}
\begin{pmatrix} \Delta x \\ \Delta y \end{pmatrix}
\qquad\Longleftrightarrow\qquad \Delta\mathbf{F} \approx J\,\Delta\mathbf{x} .
```
Pe linia ``i`` a lui ``J`` stau derivatele parțiale ale componentei ``i`` a cîmpului, pe coloana ``j`` derivatele în raport cu variabila ``j``. Matricea Jacobiană este **derivata** unui cîmp de vectori: ea conține toate ratele locale de schimbare ale sistemului.

*Exemplu:* pentru competiția căprioare–elani cu ``\alpha = 2``, ``\beta = 1``, adică ``D' = 3D - D^2 - 2DM`` și ``M' = 2M - M^2 - DM``,
```math
J(D, M) = \begin{pmatrix} 3 - 2D - 2M & -2D \\ -M & 2 - D - 2M \end{pmatrix} .
```

### 1.4. Sistemul liniarizat
Fie sistemul neliniar ``\mathbf{x}' = \mathbf{F}(\mathbf{x})`` și ``\mathbf{x}^*`` un **echilibru**, ``\mathbf{F}(\mathbf{x}^*) = \mathbf{0}``. Notăm cu ``\mathbf{u} = \mathbf{x} - \mathbf{x}^*`` abaterea de la echilibru. Cum ``\mathbf{x}^*`` este constant, ``\mathbf{u}' = \mathbf{x}'``, deci
```math
\mathbf{u}' = \mathbf{F}(\mathbf{x}^* + \mathbf{u}) \approx \underbrace{\mathbf{F}(\mathbf{x}^*)}_{=\,\mathbf{0}} + J(\mathbf{x}^*)\,\mathbf{u}
\qquad\Longrightarrow\qquad \mathbf{u}' = J(\mathbf{x}^*)\,\mathbf{u} .
```
Este exact calculul din Cursul 3, în care derivata ``f'(x^*)`` a fost înlocuită cu matricea ``J(\mathbf{x}^*)``. Am obținut un **sistem liniar cu coeficienți constanți**, pe care știm să îl studiem din Cursul 8.

> 📌 **Teorema de stabilitate prin liniarizare** (A. M. Liapunov, 1892). Fie ``\mathbf{x}^*`` un echilibru al sistemului ``\mathbf{x}' = \mathbf{F}(\mathbf{x})`` și ``J = J(\mathbf{x}^*)``.
> * Dacă **toate** valorile proprii ale lui ``J`` au ``\operatorname{Re}\lambda < 0``, atunci ``\mathbf{x}^*`` este **stabil**: perturbațiile mici se sting exponențial.
> * Dacă **măcar una** are ``\operatorname{Re}\lambda > 0``, atunci ``\mathbf{x}^*`` este **instabil**.
> * Dacă cea mai mare parte reală este ``0``, teorema **nu decide**.
>
> Pentru două variabile: ``\mathbf{x}^*`` este stabil dacă ``\operatorname{tr} J < 0`` și ``\det J > 0``, și instabil dacă ``\det J < 0`` sau ``\operatorname{tr} J > 0``.

Un echilibru în care nicio valoare proprie a lui ``J`` nu are partea reală ``0`` se numește **hiperbolic**. Pentru echilibrele hiperbolice liniarizarea spune mai mult decît „stabil” sau „instabil”:

> 🛡️ **Teorema Hartman–Grobman** (D. M. Grobman, 1959; P. Hartman, 1960). Dacă ``\mathbf{x}^*`` este hiperbolic, atunci în vecinătatea lui ``\mathbf{x}^*`` portretul de fază al sistemului neliniar este o copie **deformată continuu** a portretului de fază al sistemului liniar ``\mathbf{u}' = J\,\mathbf{u}``: traiectoriile unuia se transformă în traiectoriile celuilalt, cu păstrarea sensului de parcurgere.

În practică (în afara cazurilor de graniță: centru, nod degenerat, valoare proprie ``0``), **tipul** echilibrului se păstrează: un punct șa al liniarizării este un punct șa al sistemului neliniar, un nod este un nod, o spirală este o spirală. Dreptele proprii ale liniarizării devin însă **curbe** tangente la ele în ``\mathbf{x}^*``.

Pe scurt, criteriile de stabilitate din Cursurile 3, 4 și 8 se generalizează astfel:

| | o variabilă | mai multe variabile |
| :--- | :---: | :---: |
| timp continuu, ``\mathbf{x}' = \mathbf{F}(\mathbf{x})`` | ``f'(x^*) < 0`` | toate valorile proprii ale lui ``J(\mathbf{x}^*)`` au ``\operatorname{Re}\lambda < 0`` |
| timp discret, ``\mathbf{x}_{n+1} = \mathbf{F}(\mathbf{x}_n)`` | ``\lvert f'(x^*)\rvert < 1`` | toate valorile proprii ale lui ``J(\mathbf{x}^*)`` au ``\lvert\lambda\rvert < 1`` |

### ✅ Verificare rapidă
Pentru modelul rîșilor și iepurilor din Cursul 5, ``I' = I - R\,I``, ``R' = R\,I - R``, calculați matricea Jacobiană în cele două echilibre, ``(0, 0)`` și ``(1, 1)``. Ce spune teorema de stabilitate prin liniarizare despre fiecare?
"""

# ╔═╡ 91f7eb7c-c71e-4318-90dc-3bdadc99c26c
hint(md"``J(I, R) = \begin{pmatrix} 1 - R & -I \\ R & I - 1 \end{pmatrix}``. În ``(0, 0)``: ``J = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}``, cu ``\lambda = 1`` și ``\lambda = -1``: **punct șa** (instabil), cum am văzut pe desen în Cursul 5. În ``(1, 1)``: ``J = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}``, ``\operatorname{tr} J = 0``, ``\det J = 1``, deci ``\lambda = \pm i``. Echilibrul **nu este hiperbolic**, deci teorema **nu decide**: liniarizarea este un centru, dar sistemul neliniar ar putea avea la fel de bine o spirală (secțiunea 3). Că ``(1, 1)`` este cu adevărat un centru vom demonstra în Cursul 10.")

# ╔═╡ a1b2c3d4-0003-4a00-8000-000000000003
md"""
## 🦌 2. Analiza locală, pas cu pas
Procedura este aceeași pentru orice sistem din plan:
1. Găsim **echilibrele**, rezolvînd ``f(x, y) = 0`` și ``g(x, y) = 0`` (Cursul 5).
2. Calculăm **matricea Jacobiană** ``J(x, y)``.
3. O evaluăm în **fiecare** echilibru.
4. Din ``\operatorname{tr} J`` și ``\det J`` (harta din Cursul 8) sau din valorile proprii aflăm **tipul** și **stabilitatea**.
5. Verificăm că echilibrul este **hiperbolic**; altfel concluzia nu este garantată (secțiunea 3).

### 2.1. Clarinetul lui Rayleigh
Revenim la clarinetul din Cursul 6, cu ``\mu = 1``:
```math
\begin{aligned}
x' &= v \\
v' &= -x + v - v^3 .
\end{aligned}
```
Din ``x' = 0`` rezultă ``v = 0``, apoi din ``v' = 0`` rezultă ``x = 0``: singurul echilibru este ``(0, 0)``. Jacobiana este
```math
J(x, v) = \begin{pmatrix} 0 & 1 \\ -1 & 1 - 3v^2 \end{pmatrix},
\qquad
J(0, 0) = \begin{pmatrix} 0 & 1 \\ -1 & 1 \end{pmatrix} .
```
Avem ``\operatorname{tr} J = 1 > 0``, ``\det J = 1`` și ``(\operatorname{tr} J)^2 - 4\det J = -3 < 0``, deci valorile proprii sînt complexe, ``\lambda = \frac{1 \pm i\sqrt3}{2}``, cu partea reală pozitivă: echilibrul este hiperbolic și este o **spirală instabilă**. Argumentul intuitiv din Cursul 6 („``v^3`` este neglijabil lîngă echilibru”) este acum o consecință a teoremei Hartman–Grobman.

În figură, traiectoria mov a sistemului neliniar și traiectoria portocalie a sistemului liniarizat ``\mathbf{u}' = J\,\mathbf{u}`` pornesc din același punct, ``(0.1, 0)``.
"""

# ╔═╡ a1b2c3d4-0005-4a00-8000-000000000005
let
	F(u) = (u[2], -u[1] + u[2] - u[2]^3)
	J = jacobiana(F, [0.0, 0.0])
	u0 = (0.1, 0.0)
	T = 30.0
	t, (X, V) = solutie(F, u0, T)
	# soluția sistemului liniarizat: u(t) = exp(tJ) u₀ (Cursul 8)
	tl = range(0, T, length = 3000)
	L = [exp(s * J) * collect(u0) for s in tl]
	k = something(findfirst(z -> maximum(abs, z) > 3.5, L), length(L))
	tl, L = tl[1:k], L[1:k]

	fig = Figure(size = (1200, 520))
	ax1 = Axis(fig[1, 1], title = "Clarinetul lui Rayleigh: x' = v,  v' = −x + v − v³",
		subtitle = "J(0, 0): λ = " * join(unique(fmtλ.(eigvals(J))), ",  ") * " — spirală instabilă",
		xlabel = "Deplasarea ancii (x)", ylabel = "Viteza (v)", aspect = 1, limits = (-3, 3, -3, 3))
	cimp!(ax1, F, (-3, 3), (-3, 3), densitate = 0.8)
	lines!(ax1, first.(L), last.(L), color = :darkorange, linewidth = 2.5, linestyle = :dash,
		label = "sistemul liniarizat")
	lines!(ax1, X, V, color = :purple, linewidth = 2.5, label = "sistemul neliniar")
	echilibru!(ax1, 0, 0, false)
	axislegend(ax1, position = :rt, backgroundcolor = (:white, 0.85))

	ax2 = Axis(fig[1, 2], title = "Deplasarea în timp", xlabel = "Timp (t)", ylabel = "x(t)",
		limits = (0, T, -3, 3))
	hlines!(ax2, 0, color = :gray50, linestyle = :dash)
	lines!(ax2, tl, first.(L), color = :darkorange, linewidth = 2.5, linestyle = :dash)
	lines!(ax2, t, X, color = :purple, linewidth = 2.5)
	fig
end

# ╔═╡ a1b2c3d4-0006-4a00-8000-000000000006
md"""
**Ce observăm:** la început cele două traiectorii coincid: oscilații a căror amplitudine crește ca ``e^{t/2}``. Cînd amplitudinea devine comparabilă cu ``1``, termenul ``-v^3`` nu mai este neglijabil: soluția sistemului liniarizat crește la nesfîrșit, iar cea a sistemului neliniar se oprește pe **ciclul limită**. Liniarizarea descrie corect sistemul **numai lîngă echilibru**; ciclul limită este un obiect **global**, pe care ``J(0, 0)`` nu îl poate vedea.

### 2.2. Competiția căprioare–elani
Luăm modelul din Cursul 5 cu ``\alpha = 2`` și ``\beta = 1``:
```math
\begin{aligned}
D' &= D\,(3 - D - 2M) \\
M' &= M\,(2 - M - D) .
\end{aligned}
```
Echilibrele sînt ``(0, 0)``, ``(3, 0)``, ``(0, 2)`` și ``(1, 1)`` (din ``D + 2M = 3`` și ``D + M = 2``). Evaluăm Jacobiana din secțiunea 1.3 în fiecare dintre ele:

| Echilibrul | ``J`` | ``\operatorname{tr} J`` | ``\det J`` | Valorile proprii | Tipul |
| :---: | :---: | :---: | :---: | :---: | :--- |
| ``(0, 0)`` | ``\begin{pmatrix} 3 & 0 \\ 0 & 2 \end{pmatrix}`` | ``5`` | ``6`` | ``3,\ 2`` | nod instabil |
| ``(3, 0)`` | ``\begin{pmatrix} -3 & -6 \\ 0 & -1 \end{pmatrix}`` | ``-4`` | ``3`` | ``-3,\ -1`` | nod stabil |
| ``(0, 2)`` | ``\begin{pmatrix} -1 & 0 \\ -2 & -2 \end{pmatrix}`` | ``-3`` | ``2`` | ``-1,\ -2`` | nod stabil |
| ``(1, 1)`` | ``\begin{pmatrix} -1 & -2 \\ -1 & -1 \end{pmatrix}`` | ``-2`` | ``-1`` | ``-1 \pm \sqrt2`` | punct șa |

(Primele trei matrice sînt triunghiulare, deci valorile proprii sînt pe diagonală.) Toate cele patru echilibre sînt hiperbolice, deci concluziile sînt sigure: două echilibre stabile, adică **bistabilitate**, exact ce prezisese metoda null-clinelor în Cursul 5.

> 🔗 **Criteriul invaziei este o valoare proprie.** În ``(3, 0)`` (doar căprioare) valoarea proprie ``-1 = 2 - 3\beta`` corespunde direcției ``M``: este rata de creștere a cîtorva elani sosiți pe un teritoriu ocupat de căprioare, ``M' \approx M\,(2 - 3\beta)``, din Cursul 5. Elanii nu pot invada pentru că această valoare proprie este negativă.

Punctul șa ``(1, 1)`` are două direcții proprii: ``\mathbf{v}_s = (\sqrt2, 1)``, pentru ``\lambda = -1 - \sqrt2 < 0``, și ``\mathbf{v}_i = (\sqrt2, -1)``, pentru ``\lambda = -1 + \sqrt2 > 0``. Traiectoriile care intră în punctul șa formează **separatoarea** (Cursul 5): curba tangentă în ``(1, 1)`` la ``\mathbf{v}_s``, care desparte bazinul de atracție al lui ``(3, 0)`` de cel al lui ``(0, 2)``. În figură separatoarea este neagră, iar traiectoriile care pleacă din punctul șa (tangente la ``\mathbf{v}_i``) sînt portocalii.
"""

# ╔═╡ 7579da9c-4c1c-40f9-9d6e-a464b6b1d068
begin
	# competiția căprioare–elani (Cursul 5) cu α = 2, β = 1
	comp_F(u) = (u[1] * (3 - u[1] - 2u[2]), u[2] * (2 - u[2] - u[1]))
	J_sa = jacobiana(comp_F, [1.0, 1.0])            # Jacobiana în punctul șa (1, 1)
	E_sa = eigen(J_sa)                              # valorile proprii, în ordine crescătoare
	v_stabil, v_instabil = E_sa.vectors[:, 1], E_sa.vectors[:, 2]

	# separatoarea: traiectoriile care intră în punctul șa, calculate înapoi în timp
	sep_comp = [last(solutie(comp_F, (1.0, 1.0) .+ s * 1e-4 .* Tuple(v_stabil), -20; lim = 6))
		for s in (-1, 1)]
	# traiectoriile care pleacă din punctul șa
	inst_comp = [last(solutie(comp_F, (1.0, 1.0) .+ s * 1e-4 .* Tuple(v_instabil), 30))
		for s in (-1, 1)]
	nothing
end

# ╔═╡ a1b2c3d4-0007-4a00-8000-000000000007
let
	fig = Figure(size = (900, 650))
	ax = Axis(fig[1, 1], title = "Competiția căprioare–elani (α = 2, β = 1)",
		subtitle = "bistabilitate: cîștigă specia de partea căreia pornim față de separatoare",
		xlabel = "Căprioare (D)", ylabel = "Elani (M)", aspect = 1, limits = (-0.05, 3.5, -0.05, 3.5))
	cimp!(ax, comp_F, (0, 3.5), (0, 3.5), densitate = 0.8)
	for (k, (X, Y)) in enumerate(sep_comp)
		lines!(ax, X, Y, color = :black, linewidth = 3,
			label = k == 1 ? "separatoarea (tangentă la v_s)" : nothing)
	end
	for (k, (X, Y)) in enumerate(inst_comp)
		lines!(ax, X, Y, color = :darkorange, linewidth = 3,
			label = k == 1 ? "traiectorii care pleacă din (1, 1)" : nothing)
	end
	for (D, M, stabil, nume) in [(0, 0, false, "nod instabil"), (3, 0, true, "nod stabil"),
			(0, 2, true, "nod stabil"), (1, 1, false, "punct șa")]
		echilibru!(ax, D, M, stabil)
		text!(ax, D, M, text = nume, align = (:left, D == M == 1 ? :top : :bottom),
			offset = (10, D == M == 1 ? -10 : 8), fontsize = 15)
	end
	axislegend(ax, position = :rt, backgroundcolor = (:white, 0.85))
	fig
end

# ╔═╡ b43e5544-211b-4331-8702-3ea6dd86cc55
md"""
### 🎛️ Experimentați
**Lupa.** În stînga, sistemul neliniar într-un pătrat de latură ``2\rho`` în jurul punctului șa ``(1, 1)``; în dreapta, sistemul liniarizat ``\mathbf{u}' = J\,\mathbf{u}`` în același pătrat. Liniile punctate sînt direcțiile proprii ``\mathbf{v}_s`` (negru) și ``\mathbf{v}_i`` (portocaliu). Micșorați ``\rho``.

Raza lupei ``\rho``: $(@bind ρ_lupa PlutoUI.Slider([1.0, 0.7, 0.5, 0.3, 0.2, 0.1, 0.05], show_value=true, default=1.0))
"""

# ╔═╡ 91924881-8271-4f71-9a74-ddfcd7798089
let
	ρ = ρ_lupa
	lin(u) = Tuple(J_sa * [u[1] - 1, u[2] - 1])      # cîmpul sistemului liniarizat
	lim = (1 - ρ, 1 + ρ, 1 - ρ, 1 + ρ)
	fig = Figure(size = (1200, 600))
	ax1 = Axis(fig[1, 1], title = "Sistemul neliniar", subtitle = "fereastra [1 − ρ, 1 + ρ]², ρ = $ρ",
		xlabel = "Căprioare (D)", ylabel = "Elani (M)", aspect = 1, limits = lim)
	ax2 = Axis(fig[1, 2], title = "Sistemul liniarizat u' = J(1, 1) u",
		subtitle = "J = [−1 −2; −1 −1],  λ = −1 ± √2", xlabel = "Căprioare (D)", ylabel = "Elani (M)",
		aspect = 1, limits = lim)
	cimp!(ax1, comp_F, (1 - ρ, 1 + ρ), (1 - ρ, 1 + ρ))
	cimp!(ax2, lin, (1 - ρ, 1 + ρ), (1 - ρ, 1 + ρ))
	for ax in (ax1, ax2)
		for (v, cul) in ((v_stabil, :black), (v_instabil, :darkorange))
			lines!(ax, [1 - 3v[1], 1 + 3v[1]], [1 - 3v[2], 1 + 3v[2]], color = cul,
				linestyle = :dot, linewidth = 2)
		end
	end
	for (X, Y) in sep_comp
		lines!(ax1, X, Y, color = :black, linewidth = 3)
	end
	for (X, Y) in inst_comp
		lines!(ax1, X, Y, color = :darkorange, linewidth = 3)
	end
	echilibru!(ax1, 1, 1, false)
	echilibru!(ax2, 1, 1, false)
	fig
end

# ╔═╡ 7db5f3f0-b7d4-4235-ae9b-09877f9c7e29
md"""
### 🤔 Ce am observat?
* Pentru ``\rho = 1`` cele două figuri sînt foarte diferite: separatoarea și traiectoriile portocalii sînt **curbe**, care duc spre ``(0, 0)``, ``(3, 0)`` și ``(0, 2)``, în timp ce sistemul liniarizat are un singur echilibru și trimite traiectoriile la infinit.
* Cu cît micșorăm lupa, cu atît curbele se apropie de dreptele proprii; pentru ``\rho = 0.05`` cele două portrete de fază nu se mai pot deosebi. Aceasta este, văzută cu ochii, teorema Hartman–Grobman.
* Liniarizarea descrie **ce se întîmplă lîngă un echilibru**, nu **unde ajung** traiectoriile. Pentru imaginea de ansamblu trebuie să liniarizăm în **fiecare** echilibru și să combinăm rezultatele cu null-clinele (Cursul 5).

### ✅ Verificare rapidă
În Cursul 5, pentru ``\alpha = 1`` și ``\beta = 0.5``, modelul ``D' = D\,(3 - D - M)``, ``M' = M\,(2 - M - 0.5D)`` are echilibrul de coexistență ``(2, 1)``. Calculați ``J(2, 1)`` și stabiliți tipul acestui echilibru.
"""

# ╔═╡ 8a55514b-3674-43ad-9d8b-8d0f5de6ae17
hint(md"``J(D, M) = \begin{pmatrix} 3 - 2D - M & -D \\ -0.5M & 2 - 2M - 0.5D \end{pmatrix}``, deci ``J(2, 1) = \begin{pmatrix} -2 & -2 \\ -0.5 & -1 \end{pmatrix}``. Avem ``\operatorname{tr} J = -3 < 0``, ``\det J = 2 - 1 = 1 > 0`` și ``(\operatorname{tr} J)^2 - 4\det J = 5 > 0``: **nod stabil**, cu ``\lambda = \frac{-3 \pm \sqrt5}{2}``, adică ``\lambda \approx -0.38`` și ``\lambda \approx -2.62``. Coexistența este stabilă, cum prezisese criteriul invaziei.")

# ╔═╡ a1b2c3d4-0008-4a00-8000-000000000008
md"""
## ⚠️ 3. Cînd liniarizarea nu decide
Ambele teoreme din secțiunea 1.4 cer ca valorile proprii să nu aibă partea reală ``0``. Cînd această condiție este încălcată, termenii neliniari pe care i-am neglijat devin cei care decid, la fel ca pentru ``x' = \pm x^3`` din Cursul 3. Sînt două cazuri: valori proprii **pur imaginare** și valoarea proprie **zero**.

### 3.1. Valori proprii pur imaginare: centru sau spirală?
Considerăm familia de sisteme
```math
\begin{aligned}
x' &= -y + s\,x\,(x^2 + y^2) \\
y' &= x + s\,y\,(x^2 + y^2) ,
\end{aligned}
```
unde ``s`` este un parametru. Termenii care conțin ``s`` sînt de ordinul trei, deci derivatele lor parțiale se anulează în origine și, **pentru orice** ``s``,
```math
J(0, 0) = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}, \qquad \lambda = \pm i .
```
Liniarizarea prezice un **centru**. Ce se întîmplă de fapt?

### 🎛️ Experimentați
Traiectoria pornește din ``(0.8, 0)``. În dreapta, distanța ``r(t)`` pînă la origine; linia punctată este predicția liniarizării (un cerc, deci ``r`` constant).

Parametrul ``s``: $(@bind s_im PlutoUI.Slider(-1.0:0.25:1.0, show_value=true, default=0.25))
"""

# ╔═╡ a1b2c3d4-0016-4a00-8000-000000000016
let
	s = s_im
	F(u) = (-u[2] + s * u[1] * (u[1]^2 + u[2]^2), u[1] + s * u[2] * (u[1]^2 + u[2]^2))
	T = 40.0
	t, (X, Y) = solutie(F, (0.8, 0.0), T; lim = 2.5)
	R = sqrt.(X .^ 2 .+ Y .^ 2)
	tip = s < 0 ? "spirală stabilă (lentă)" : s > 0 ? "spirală instabilă" : "centru"

	fig = Figure(size = (1200, 520))
	ax1 = Axis(fig[1, 1], title = "s = $s:  " * tip, subtitle = "J(0, 0) = [0 −1; 1 0],  λ = ±i pentru orice s",
		xlabel = "x", ylabel = "y", aspect = 1, limits = (-2, 2, -2, 2))
	cimp!(ax1, F, (-2, 2), (-2, 2), densitate = 0.8)
	lines!(ax1, X, Y, color = :crimson, linewidth = 2)
	scatter!(ax1, [0.8], [0.0], color = :crimson, markersize = 12)
	echilibru!(ax1, 0, 0, s < 0 ? true : s > 0 ? false : nothing)

	ax2 = Axis(fig[1, 2], title = "Distanța pînă la origine", subtitle = "r' = s r³",
		xlabel = "Timp (t)", ylabel = "r(t)", limits = (0, T, 0, 2.5))
	hlines!(ax2, 0.8, color = :darkorange, linestyle = :dot, linewidth = 2.5,
		label = "liniarizarea: r = 0.8")
	lines!(ax2, t, R, color = :crimson, linewidth = 3, label = "sistemul neliniar")
	axislegend(ax2, position = :rt)
	fig
end

# ╔═╡ a1b2c3d4-0011-4a00-8000-000000000011
md"""
### 🤔 Ce am observat?
* Deși cele trei tipuri de sisteme au **aceeași** liniarizare, comportamentul real este diferit: pentru ``s < 0`` o spirală stabilă, pentru ``s > 0`` o spirală instabilă, iar doar pentru ``s = 0`` un centru adevărat.
* Explicația: cu ``r^2 = x^2 + y^2`` avem ``(r^2)' = 2x\,x' + 2y\,y' = 2s\,r^4``, deci ``r' = s\,r^3``. Termenii de ordinul trei, pe care liniarizarea îi neglijează, decid singuri dacă ``r`` crește sau scade.
* Spiralele de acest tip sînt **lente**: pentru ``s < 0``, ``r(t)`` scade ca ``1/\sqrt{t}``, nu exponențial ca la o spirală hiperbolică.

Am întîlnit deja două sisteme cu ``\lambda = \pm i``: **rîșii și iepurii** în ``(1, 1)``, care au un centru adevărat (Cursul 10), și **clarinetul** cu ``\mu = 0``, în care termenul ``-v^3`` produce o spirală stabilă lentă (secțiunea 3.3).

### 3.2. Valoarea proprie zero și stabilitatea structurală
Considerăm sistemul liniar (care este propria sa liniarizare)
```math
\begin{aligned}
x' &= x - 2y \\
y' &= (3 + \epsilon)\,x - 6y ,
\end{aligned}
\qquad
\operatorname{tr} J = -5, \qquad \det J = -6 + 2(3 + \epsilon) = 2\epsilon .
```
Pentru ``\epsilon = 0`` valorile proprii sînt ``\lambda_1 = 0`` și ``\lambda_2 = -5``. Ecuațiile ``x' = 0`` și ``y' = 0`` se reduc atunci la aceeași ecuație, ``x = 2y``, deci sistemul nu are un echilibru izolat, ci o **dreaptă de echilibre**. Ce se întîmplă dacă modificăm puțin coeficientul ``3``?

### 🎛️ Experimentați
În dreapta, poziția punctului ``(\operatorname{tr} J, \det J)`` pe harta urmă–determinant din Cursul 8.

Perturbația ``\epsilon``: $(@bind ϵ_pert PlutoUI.Slider(-0.6:0.05:0.6, show_value=true, default=0.0))
"""

# ╔═╡ a1b2c3d4-0013-4a00-8000-000000000013
let
	ϵ = abs(ϵ_pert) < 1e-9 ? 0.0 : ϵ_pert
	M = [1.0 -2.0; 3+ϵ -6.0]
	F(u) = (M[1, 1] * u[1] + M[1, 2] * u[2], M[2, 1] * u[1] + M[2, 2] * u[2])
	tip, stabil = tip_continuu(M)
	λ = eigvals(M)

	fig = Figure(size = (1200, 540))
	ax1 = Axis(fig[1, 1], title = "x' = x − 2y,  y' = (3 + ϵ)x − 6y,  ϵ = $ϵ",
		subtitle = tip * ";  λ = " * join(unique(fmtλ.(λ)), ",  "),
		xlabel = "x", ylabel = "y", aspect = 1, limits = (-2, 2, -2, 2))
	cimp!(ax1, F, (-2, 2), (-2, 2), densitate = 0.8)
	if ϵ == 0
		lines!(ax1, [-2, 2], [-1, 1], color = :royalblue, linewidth = 3, label = "dreapta de echilibre y = x/2")
		axislegend(ax1, position = :lt, backgroundcolor = (:white, 0.85))
	else
		V = real.(eigvecs(M))
		for k in 1:2
			lines!(ax1, [-6V[1, k], 6V[1, k]], [-6V[2, k], 6V[2, k]], color = :purple,
				linestyle = :dash, linewidth = 2)
		end
		echilibru!(ax1, 0, 0, stabil)
	end

	ax2 = Axis(fig[1, 2], title = "Harta urmă–determinant (detaliu)",
		subtitle = @sprintf("tr J = −5,  det J = 2ϵ = %.2f", 2ϵ), xlabel = "tr J", ylabel = "det J",
		limits = (-7, 1, -1.5, 1.5))
	poly!(ax2, Rect2f(-7, 0, 7, 1.5), color = (:seagreen, 0.12))
	hlines!(ax2, 0, color = :black, linewidth = 1.5)
	vlines!(ax2, 0, color = :gray60)
	text!(ax2, -3.5, 1.2, text = "nod stabil", align = (:center, :center), fontsize = 16, color = :gray20)
	text!(ax2, -3.5, -1.2, text = "punct șa", align = (:center, :center), fontsize = 16, color = :gray20)
	scatter!(ax2, [-5.0], [2ϵ], color = :crimson, markersize = 18, strokewidth = 1.5)
	fig
end

# ╔═╡ a1b2c3d4-0014-4a00-8000-000000000014
md"""
### 🤔 Ce am observat?
* ``\epsilon < 0``: ``\det J < 0``, originea este un **punct șa**. ``\epsilon > 0``: ``\det J > 0``, ``\operatorname{tr} J < 0`` și ``(\operatorname{tr} J)^2 - 4\det J = 25 - 8\epsilon > 0``, deci originea este un **nod stabil**. Pentru ``\epsilon = 0`` punctul de pe hartă este chiar pe granița ``\det J = 0`` dintre cele două regiuni.
* O modificare oricît de mică a coeficientului ``3`` schimbă **calitativ** portretul de fază: dreapta de echilibre dispare, iar ce rămîne poate fi un echilibru stabil sau unul instabil.

> 🧱 Un sistem se numește **structural stabil** dacă portretul său de fază își păstrează aspectul calitativ (numărul, tipul și stabilitatea echilibrelor) cînd ecuațiile sînt perturbate puțin. Un sistem cu un echilibru **nehiperbolic** nu este structural stabil. În biologie parametrii sînt cunoscuți doar aproximativ, deci concluziile unui model sînt credibile numai dacă nu depind de cazuri de graniță.

Modelul rîșilor și iepurilor este un exemplu: centrul său dispare la cea mai mică modificare a ecuațiilor (Cursul 6 și Exercițiul 1).

### 3.3. Valorile proprii pe axa imaginară și bifurcațiile
Cazurile de graniță nu sînt totuși doar curiozități. Cînd un parametru al modelului variază, valorile proprii ale lui ``J`` se mișcă în planul complex, iar stabilitatea se poate schimba **numai** dacă o valoare proprie traversează axa imaginară. Exact în acele momente au loc **bifurcațiile** din Cursul 6:

| Ce se întîmplă cu valorile proprii ale lui ``J`` | Bifurcația | Exemple |
| :--- | :--- | :--- |
| o valoare proprie reală trece prin ``0`` | transcritică, șa-nod | pescuitul (Cursul 6); habitatele sursă–pierdere, ``m = 1`` (Cursul 8) |
| o pereche ``\alpha \pm i\beta`` traversează axa imaginară (``\alpha = 0``) | Hopf | clarinetul, ``\mu = 0``; paradoxul îmbogățirii, ``K = 7/3`` (Exercițiul 3) |

Pentru clarinetul ``x' = v``, ``v' = -x + \mu v - v^3`` avem
```math
J(0, 0) = \begin{pmatrix} 0 & 1 \\ -1 & \mu \end{pmatrix}, \qquad
\operatorname{tr} J = \mu, \quad \det J = 1, \qquad
\lambda = \frac{\mu \pm i\sqrt{4 - \mu^2}}{2} \quad (\lvert\mu\rvert < 2) .
```
Cînd ``\mu`` trece prin ``0``, cele două valori proprii traversează axa imaginară de la stînga la dreapta: **bifurcația Hopf**.

### 🎛️ Experimentați
În stînga, valorile proprii ale lui ``J(0, 0)`` (zona verde: ``\operatorname{Re}\lambda < 0``). În dreapta, două traiectorii: una pornește lîngă echilibru, din ``(0.05, 0)``, cealaltă din ``(1.5, 0)``.

Parametrul ``\mu``: $(@bind μ_cl PlutoUI.Slider(-0.5:0.05:1.0, show_value=true, default=-0.2))
"""

# ╔═╡ 474f0236-bfb7-4026-b919-cd310c6dbee9
let
	μ = abs(μ_cl) < 1e-9 ? 0.0 : μ_cl
	F(u) = (u[2], -u[1] + μ * u[2] - u[2]^3)
	J = [0.0 1.0; -1.0 μ]
	λ = eigvals(J)
	tip = μ < 0 ? "spirală stabilă" : μ > 0 ? "spirală instabilă, înconjurată de un ciclu limită" :
		"liniarizarea: centru; de fapt spirală stabilă lentă"
	T = 80.0
	_, (X1, V1) = solutie(F, (0.05, 0.0), T)
	_, (X2, V2) = solutie(F, (1.5, 0.0), T)

	fig = Figure(size = (1200, 540))
	ax1 = Axis(fig[1, 1], title = "Valorile proprii ale lui J(0, 0)",
		subtitle = "λ = " * join(unique(fmtλ.(λ)), ",  "),
		xlabel = "Re λ", ylabel = "Im λ", aspect = 1, limits = (-1.2, 1.2, -1.4, 1.4))
	poly!(ax1, Rect2f(-1.2, -1.4, 1.2, 2.8), color = (:seagreen, 0.12))
	hlines!(ax1, 0, color = :gray70)
	vlines!(ax1, 0, color = :black, linewidth = 1.5)
	scatter!(ax1, real.(λ), imag.(λ), color = :crimson, markersize = 16)

	ax2 = Axis(fig[1, 2], title = "Clarinetul, μ = $μ", subtitle = tip,
		xlabel = "Deplasarea ancii (x)", ylabel = "Viteza (v)", aspect = 1, limits = (-2, 2, -2, 2))
	cimp!(ax2, F, (-2, 2), (-2, 2), densitate = 0.8)
	lines!(ax2, X2, V2, color = :darkorange, linewidth = 1.5)
	lines!(ax2, X1, V1, color = :purple, linewidth = 1.5)
	echilibru!(ax2, 0, 0, μ <= 0)
	colsize!(fig.layout, 1, Relative(0.4))
	fig
end

# ╔═╡ 0ac1e6f2-5c29-46e7-9a0b-54ca8a5b7da5
md"""
**Ce observăm:** pentru ``\mu < 0`` ambele traiectorii ajung în echilibru. Pentru ``\mu > 0`` valorile proprii sînt în dreapta axei imaginare: traiectoria mov pleacă din echilibru, cea portocalie se apropie din exterior, iar amîndouă ajung pe ciclul limită, care crește cînd ``\mu`` crește. Pentru ``\mu = 0`` liniarizarea prezice un centru, dar energia ``E = \frac12(x^2 + v^2)`` satisface ``E' = -v^4 \le 0`` (calculul din Cursul 6): traiectoriile se apropie, foarte încet, de echilibru.

### ✅ Verificare rapidă
În Cursul 6, o populație care crește logistic este pescuită cu efort constant: ``x' = f(x) = r\,x\left(1 - \dfrac{x}{K}\right) - E\,x``. Calculați ``f'(0)`` și ``f'(x^*)`` în echilibrul nenul ``x^* = K\left(1 - \dfrac{E}{r}\right)``. Pentru ce valoare a efortului ``E`` liniarizarea nu decide? Ce bifurcație are loc acolo?
"""

# ╔═╡ a3c9977b-6f27-431c-96c9-d840c0c5a45b
hint(md"``f'(x) = r - \dfrac{2r\,x}{K} - E``. Atunci ``f'(0) = r - E`` și ``f'(x^*) = r - 2(r - E) - E = E - r``. Pentru ``E < r``: ``0`` este instabil și ``x^* > 0`` este stabil; pentru ``E > r``: ``x^* < 0`` (fără sens biologic), iar ``0`` devine stabil, populația dispare. Pentru ``E = r`` ambele derivate sînt ``0``, iar cele două echilibre coincid: **bifurcația transcritică**, în care valoarea proprie (aici ``f'``) trece prin ``0``.")

# ╔═╡ a1b2c3d4-0018-4a00-8000-000000000018
md"""
## 🔄 4. Sisteme discrete neliniare
Pentru un sistem discret ``\mathbf{x}_{n+1} = \mathbf{F}(\mathbf{x}_n)`` cu echilibrul ``\mathbf{x}^* = \mathbf{F}(\mathbf{x}^*)``, abaterea ``\mathbf{u}_n = \mathbf{x}_n - \mathbf{x}^*`` satisface, ca în Cursul 4,
```math
\mathbf{u}_{n+1} = \mathbf{F}(\mathbf{x}^* + \mathbf{u}_n) - \mathbf{x}^* \approx \underbrace{\mathbf{F}(\mathbf{x}^*) - \mathbf{x}^*}_{=\,\mathbf{0}} + J(\mathbf{x}^*)\,\mathbf{u}_n
\qquad\Longrightarrow\qquad \mathbf{u}_{n+1} = J(\mathbf{x}^*)\,\mathbf{u}_n ,
```
adică un model matricial ca în Cursurile 7 și 8. Teorema de stabilitate prin liniarizare devine:
* dacă **toate** valorile proprii ale lui ``J(\mathbf{x}^*)`` au ``\lvert\lambda\rvert < 1``, echilibrul este **stabil**;
* dacă **măcar una** are ``\lvert\lambda\rvert > 1``, echilibrul este **instabil**;
* dacă cel mai mare modul este ``1``, liniarizarea **nu decide**.

Pentru două variabile verificăm direct condițiile lui Jury (Cursul 8): ``\lvert\det J\rvert < 1`` și ``\lvert\operatorname{tr} J\rvert < 1 + \det J``. Fiecare latură a triunghiului de stabilitate corespunde unui alt mod de a pierde stabilitatea: ``\lambda = 1``, ``\lambda = -1`` (dublarea perioadei, Cursul 4) sau o pereche de valori proprii complexe care ajunge pe cercul unitate (oscilații care nu se mai sting).

### 4.1. Modelul gazdă–parazitoid Nicholson–Bailey
**Parazitoizii** sînt insecte (de exemplu viespi mici) care își depun ouăle în larvele altor insecte, **gazdele**; larva parazitoidului se hrănește cu gazda și o omoară. Notăm cu ``H_n`` numărul de gazde și cu ``P_n`` numărul de parazitoizi din generația ``n``. A. J. Nicholson și V. A. Bailey (1935) au propus modelul
```math
\begin{aligned}
H_{n+1} &= k\,H_n\,e^{-aP_n} \\
P_{n+1} &= c\,H_n\left(1 - e^{-aP_n}\right) ,
\end{aligned}
```
unde ``e^{-aP_n}`` este probabilitatea ca o gazdă să **scape** de parazitoizi (``a`` măsoară eficiența căutării), ``k > 1`` este factorul de creștere al gazdelor neparazitate, iar ``c`` este numărul de parazitoizi care ies dintr-o gazdă parazitată.

**Echilibrul de coexistență.** Din prima ecuație, ``1 = k\,e^{-aP^*}``, deci ``e^{-aP^*} = 1/k`` și ``P^* = \dfrac{\ln k}{a}``. Din a doua, ``P^* = c\,H^*\left(1 - \dfrac1k\right)``, deci ``H^* = \dfrac{k\ln k}{a\,c\,(k - 1)}``.

**Jacobiana.** Derivînd și folosind ``e^{-aP^*} = 1/k``:
```math
J(H^*, P^*) = \begin{pmatrix} k\,e^{-aP^*} & -a\,k\,H^*e^{-aP^*} \\ c\left(1 - e^{-aP^*}\right) & a\,c\,H^*e^{-aP^*} \end{pmatrix}
= \begin{pmatrix} 1 & -a\,H^* \\ c\left(1 - \frac1k\right) & \dfrac{a\,c\,H^*}{k} \end{pmatrix},
```
```math
\operatorname{tr} J = 1 + \frac{\ln k}{k - 1}, \qquad \det J = \frac{a\,c\,H^*}{k} + a\,c\,H^*\left(1 - \frac1k\right) = a\,c\,H^* = \frac{k\ln k}{k - 1} .
```
**Stabilitatea.** Funcția ``g(k) = k\ln k - (k - 1)`` are ``g(1) = 0`` și ``g'(k) = \ln k > 0``, deci ``g(k) > 0`` pentru ``k > 1``, adică ``\det J > 1``. Prima condiție a lui Jury este încălcată: punctul ``(\operatorname{tr} J, \det J)`` este **deasupra** triunghiului de stabilitate, valorile proprii sînt complexe, cu ``\lvert\lambda\rvert = \sqrt{\det J} > 1``. Echilibrul este o **spirală instabilă**, oricare ar fi ``a``, ``c`` și ``k``!

### 🎛️ Experimentați
Folosim ``a = 0.05`` și ``c = 1``; pornim din ``(1.05\,H^*,\ P^*)``, adică cu doar ``5\%`` mai multe gazde decît la echilibru. Densitățile sînt raportate la valorile de echilibru, deci echilibrul este punctul ``(1, 1)``.

Factorul de creștere al gazdelor ``k``: $(@bind k_nb PlutoUI.Slider(1.1:0.1:3.0, show_value=true, default=2.0))
"""

# ╔═╡ a1b2c3d4-0020-4a00-8000-000000000020
let
	k = k_nb
	a, c = 0.05, 1.0
	F(u) = (k * u[1] * exp(-a * u[2]), c * u[1] * (1 - exp(-a * u[2])))
	P = log(k) / a
	H = k * log(k) / (a * c * (k - 1))
	J = jacobiana(F, [H, P])
	λ = eigvals(J)
	n = 40
	U = iteratii(F, (1.05H, P), n)
	h, p = first.(U) ./ H, last.(U) ./ P
	pozitiv(x) = x > 1e-4 ? x : NaN                    # pentru scara logaritmică

	fig = Figure(size = (1250, 480))
	ax1 = Axis(fig[1, 1], title = "Planul fazelor (relativ la echilibru)",
		subtitle = "culoarea arată generația n", xlabel = "Gazde H/H*", ylabel = "Parazitoizi P/P*",
		aspect = 1, limits = (0, 3, 0, 3))
	lines!(ax1, h, p, color = (:gray50, 0.5), linewidth = 1)
	scatter!(ax1, h, p, color = 0:n, colormap = :viridis, markersize = 9)
	echilibru!(ax1, 1, 1, false)

	ax2 = Axis(fig[1, 2], title = "Triunghiul de stabilitate (Cursul 8)",
		subtitle = @sprintf("tr J = %.2f,  det J = %.2f,  |λ| = %.3f", tr(J), det(J), abs(λ[1])),
		xlabel = "tr J", ylabel = "det J", limits = (-2.7, 2.7, -1.5, 2.0))
	poly!(ax2, Point2f[(-2, 1), (2, 1), (0, -1)], color = (:seagreen, 0.15),
		strokecolor = :seagreen, strokewidth = 2)
	hlines!(ax2, 0, color = :gray70)
	vlines!(ax2, 0, color = :gray70)
	ts = range(-2.7, 2.7, length = 200)
	lines!(ax2, ts, ts .^ 2 ./ 4, color = :gray50, linestyle = :dot, linewidth = 2)
	scatter!(ax2, [tr(J)], [det(J)], color = :crimson, markersize = 16, strokewidth = 1.5)

	ax3 = Axis(fig[1, 3], title = "Seriile de timp", subtitle = "scară logaritmică",
		xlabel = "Generația (n)", ylabel = "Densitate relativă", yscale = log10,
		limits = (0, n, 1e-3, 1e3))
	hlines!(ax3, 1, color = :gray50, linestyle = :dash)
	scatterlines!(ax3, 0:n, pozitiv.(h), color = :seagreen, markersize = 6, label = "gazde H/H*")
	scatterlines!(ax3, 0:n, pozitiv.(p), color = :crimson, markersize = 6, label = "parazitoizi P/P*")
	axislegend(ax3, position = :lb)
	fig
end

# ╔═╡ a1b2c3d4-0021-4a00-8000-000000000021
md"""
### 🤔 Ce am observat?
* Pentru orice ``k``, punctul ``(\operatorname{tr} J, \det J)`` este deasupra laturii ``\det J = 1`` a triunghiului: echilibrul este o spirală instabilă.
* Oscilațiile cresc de la o generație la alta, cu factorul ``\lvert\lambda\rvert``, pînă cînd densitățile ating valori extrem de mici: în realitate, cel puțin una dintre populații ar dispărea. Maximul parazitoizilor vine întotdeauna **după** maximul gazdelor, ca la rîși și iepuri.
* Cu cît ``k`` este mai mare, cu atît ``\lvert\lambda\rvert`` este mai mare și explozia oscilațiilor mai rapidă.

Modelul are o concluzie surprinzătoare: o gazdă și parazitoidul ei **nu pot coexista**. În natură însă o astfel de coexistență se observă frecvent, deci modelul neglijează ceva important (Exercițiul 5).

### ✅ Verificare rapidă
Pentru ``k = 2`` calculați ``\operatorname{tr} J``, ``\det J``, modulul ``r = \lvert\lambda\rvert`` și argumentul ``\theta`` al valorilor proprii. Cu cît crește amplitudinea oscilațiilor la fiecare generație și care este perioada lor (Cursul 8)? Comparați cu figura.
"""

# ╔═╡ a8bf949b-2854-4ef0-94c2-b04cb0921c52
hint(md"``\operatorname{tr} J = 1 + \ln 2 \approx 1.69`` și ``\det J = 2\ln 2 \approx 1.39``. Valorile proprii sînt complexe (``1.69^2 < 4 \cdot 1.39``), cu ``r = \sqrt{\det J} \approx 1.18``: amplitudinea crește cu aproximativ ``18\%`` pe generație. Din ``\lambda_1 + \lambda_2 = 2r\cos\theta = \operatorname{tr} J`` rezultă ``\cos\theta = 1.69/2.35 \approx 0.72``, deci ``\theta \approx 44^\circ`` și perioada este ``360^\circ/44^\circ \approx 8`` generații. Pe figură, primele maxime ale gazdelor sînt la distanță de aproximativ ``8`` generații (după aceea oscilațiile sînt mari, iar aproximarea liniară nu mai este valabilă).")

# ╔═╡ a1b2c3d4-0022-4a00-8000-000000000022
md"""
## 📝 5. Recapitulare și exerciții

### 🧠 Recapitulare
- 📐 **Matricea Jacobiană** este derivata unui cîmp de vectori: ``\Delta\mathbf{F} \approx J\,\Delta\mathbf{x}``. Pe linia ``i`` și coloana ``j`` stă ``\partial F_i/\partial x_j``.
- 🔍 Lîngă un echilibru ``\mathbf{x}^*``, abaterea satisface aproximativ ``\mathbf{u}' = J(\mathbf{x}^*)\,\mathbf{u}`` în timp continuu și ``\mathbf{u}_{n+1} = J(\mathbf{x}^*)\,\mathbf{u}_n`` în timp discret: criteriile din Cursul 8 se aplică matricei ``J(\mathbf{x}^*)``.
- 📌 **Stabilitate prin liniarizare:** toate ``\operatorname{Re}\lambda < 0`` (respectiv toate ``\lvert\lambda\rvert < 1``) ⟹ stabil; o valoare proprie cu ``\operatorname{Re}\lambda > 0`` (respectiv ``\lvert\lambda\rvert > 1``) ⟹ instabil.
- 🛡️ **Hartman–Grobman:** lîngă un echilibru hiperbolic, portretul de fază al sistemului neliniar este o copie deformată a celui liniarizat (punctul șa rămîne punct șa, spirala rămîne spirală).
- 🔭 Liniarizarea este **locală**: nu vede ciclurile limită (clarinetul), nici unde ajung traiectoriile (separatoarea din competiție). Pentru imaginea globală combinăm liniarizarea în fiecare echilibru cu null-clinele.
- ⚠️ Cînd ``\operatorname{Re}\lambda = 0`` (respectiv ``\lvert\lambda\rvert = 1``), liniarizarea **nu decide**: termenii neliniari pot transforma un centru în spirală. Exact în aceste cazuri au loc **bifurcațiile**, iar sistemele cu astfel de echilibre nu sînt **structural stabile**.
- 🐛 În modelul Nicholson–Bailey echilibrul de coexistență este instabil pentru orice parametri (``\det J > 1``).

| Concept | Condiția | Interpretarea biologică |
| :--- | :--- | :--- |
| **Matricea Jacobiană** ``J(\mathbf{x}^*)`` | derivatele parțiale în echilibru | cum răspunde fiecare specie, imediat, la o mică schimbare a fiecărei specii |
| **Stabilitate locală (continuu)** | toate ``\operatorname{Re}\lambda < 0``; pentru ``2 \times 2``: ``\operatorname{tr} J < 0``, ``\det J > 0`` | populațiile revin la echilibru după perturbații mici |
| **Stabilitate locală (discret)** | toate ``\lvert\lambda\rvert < 1``; pentru ``2 \times 2``: condițiile lui Jury | la fel, pentru specii cu generații discrete |
| **Echilibru hiperbolic** | nicio valoare proprie cu ``\operatorname{Re}\lambda = 0`` (``\lvert\lambda\rvert = 1``) | concluzia nu se schimbă dacă parametrii sînt estimați puțin greșit |
| **Criteriul invaziei** | valoarea proprie „transversală” într-un echilibru de pe axe | o specie rară se poate instala dacă această valoare proprie este pozitivă |

- 🔭 În Cursul 10 vom studia **sistemele conservative**, pentru care centrele sînt garantate (de ce rîșii și iepurii au un centru adevărat), și vom clasifica **bifurcațiile locale** cu ajutorul valorilor proprii.

---
### ✍️ Exerciții
**Exercițiul 1 (rîși, iepuri și iarbă limitată).** Presupunem că, fără rîși, iepurii cresc **logistic**, cu capacitatea de suport ``2``:
```math
I' = I\left(1 - \frac{I}{2}\right) - I\,R, \qquad R' = R\,(I - 1) .
```
a) Găsiți cele trei echilibre și calculați matricea Jacobiană în fiecare.

b) Stabiliți tipul fiecărui echilibru. Ce s-a întîmplat cu centrul din modelul Lotka–Volterra? Verificați cu codul de mai jos.
"""

# ╔═╡ 82f900b5-63a1-4bd5-85dc-748090e0edc8
# EXERCIȚIUL 1: verificați calculele de mînă; schimbați sistemul sau echilibrele și rulați
let
	F(u) = (u[1] * (1 - u[1] / 2) - u[1] * u[2], u[2] * (u[1] - 1))
	[(echilibru = e, J = round.(jacobiana(F, e), digits = 3),
		valori_proprii = round.(eigvals(jacobiana(F, e)), digits = 3))
		for e in ([0.0, 0.0], [2.0, 0.0], [1.0, 0.5])]
end

# ╔═╡ 3e64bf3c-35a9-4231-a340-c99e90cc64b2
hint(md"a) ``R' = 0`` dă ``R = 0`` sau ``I = 1``. Cu ``R = 0``: ``I = 0`` sau ``I = 2``. Cu ``I = 1``: ``1/2 - R = 0``. Echilibrele: ``(0, 0)``, ``(2, 0)``, ``(1, 1/2)``. ``J(I, R) = \begin{pmatrix} 1 - I - R & -I \\ R & I - 1 \end{pmatrix}``. b) ``J(0, 0) = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}``: punct șa. ``J(2, 0) = \begin{pmatrix} -1 & -2 \\ 0 & 1 \end{pmatrix}``: ``\lambda = -1, 1``, punct șa (valoarea proprie ``1`` spune că rîșii pot invada o pajiște cu iepuri la capacitatea de suport). ``J(1, 1/2) = \begin{pmatrix} -1/2 & -1 \\ 1/2 & 0 \end{pmatrix}``: ``\operatorname{tr} J = -1/2``, ``\det J = 1/2``, ``(\operatorname{tr} J)^2 - 4\det J = -7/4 < 0``, deci ``\lambda = -\frac14 \pm \frac{\sqrt7}{4}i``: **spirală stabilă**, echilibru hiperbolic. Centrul modelului Lotka–Volterra (``\lambda = \pm i``) s-a transformat, prin adăugarea limitării iepurilor, într-o spirală stabilă: oscilațiile se sting. Este un exemplu de lipsă de stabilitate structurală.")

# ╔═╡ 241ed486-df96-4270-a98a-046dbaf73189
md"""
**Exercițiul 2 (competiția în general).** Pentru modelul din Cursul 5, ``D' = D\,(3 - D - \alpha M)``, ``M' = M\,(2 - M - \beta D)``:

a) Arătați că într-un echilibru de coexistență ``(D^*, M^*)``, cu ``D^*, M^* > 0``,
```math
J(D^*, M^*) = \begin{pmatrix} -D^* & -\alpha D^* \\ -\beta M^* & -M^* \end{pmatrix} .
```
*Indicație:* scrieți ``D' = D\,g(D, M)`` și folosiți ``g(D^*, M^*) = 0``.

b) Deduceți că echilibrul de coexistență este stabil dacă ``\alpha\beta < 1`` și punct șa dacă ``\alpha\beta > 1``.

c) Calculați ``J(3, 0)`` și ``J(0, 2)`` și regăsiți criteriul invaziei din Cursul 5.
"""

# ╔═╡ 0d7d8452-0d55-4cf9-bf23-d2df4d31b755
hint(md"a) ``\partial(Dg)/\partial D = g + D\,\partial g/\partial D = 0 + D^*(-1)`` și ``\partial(Dg)/\partial M = D^*(-\alpha)``; la fel pentru ``M``. b) ``\operatorname{tr} J = -(D^* + M^*) < 0`` întotdeauna, iar ``\det J = D^*M^*(1 - \alpha\beta)``. Deci ``\alpha\beta < 1`` ⟹ ``\det J > 0``, stabil; ``\alpha\beta > 1`` ⟹ ``\det J < 0``, punct șa. (Pentru ``\alpha = 2``, ``\beta = 1``: ``\det J = 1 \cdot 1 \cdot (1 - 2) = -1``, ca în secțiunea 2.2.) c) ``J(3, 0) = \begin{pmatrix} -3 & -3\alpha \\ 0 & 2 - 3\beta \end{pmatrix}``, cu valorile proprii ``-3`` și ``2 - 3\beta``; ``J(0, 2) = \begin{pmatrix} 3 - 2\alpha & 0 \\ -2\beta & -2 \end{pmatrix}``, cu valorile proprii ``3 - 2\alpha`` și ``-2``. Elanii pot invada ``(3, 0)`` dacă ``\beta < 2/3``, căprioarele pot invada ``(0, 2)`` dacă ``\alpha < 3/2``: exact criteriul din Cursul 5. Dacă ambele specii pot invada, ``\alpha\beta < 3/2 \cdot 2/3 = 1``, deci coexistența este stabilă; dacă niciuna nu poate, ``\alpha\beta > 1``, iar echilibrul de coexistență este un punct șa (bistabilitate).")

# ╔═╡ a7f310d0-1a1f-418b-b67b-afb87fecdb53
md"""
**Exercițiul 3 (paradoxul îmbogățirii, explicat).** Modelul Rosenzweig–MacArthur din Cursul 6,
```math
I' = I\left(1 - \frac{I}{K}\right) - \frac{I}{1 + I}\,R, \qquad R' = 0.5\,\frac{I}{1 + I}\,R - 0.2\,R ,
```
are echilibrul de coexistență ``I^* = 2/3``, ``R^* = \left(1 - \dfrac{I^*}{K}\right)(1 + I^*)``.

a) Arătați că ``J_{22} = 0`` și ``J_{12} J_{21} < 0`` în ``(I^*, R^*)``. Deduceți că ``\det J > 0``, deci stabilitatea depinde doar de semnul lui ``\operatorname{tr} J = J_{11}``.

b) Rulați codul de mai jos pentru ``K = 2`` și ``K = 3``. Ce tip are echilibrul în fiecare caz?

c) *(opțional)* Se poate arăta că ``J_{11} = \dfrac{I^*}{1 + I^*}\,h'(I^*)``, unde ``h(I) = \left(1 - \dfrac{I}{K}\right)(1 + I)`` este null-clina iepurilor (cocoașa). Explicați de ce rezultă **regula vîrfului** din Cursul 6 și regăsiți pragul ``K = 7/3``.
"""

# ╔═╡ 8a3594bc-9c59-413c-9f7b-d7dcd9079d00
# EXERCIȚIUL 3: modificați K și rulați
let
	K = 2.0
	F(u) = (u[1] * (1 - u[1] / K) - u[1] / (1 + u[1]) * u[2], 0.5 * u[1] / (1 + u[1]) * u[2] - 0.2 * u[2])
	I = 2 / 3
	R = (1 - I / K) * (1 + I)
	J = jacobiana(F, [I, R])
	(echilibru = (I, R), J = round.(J, digits = 4), urma = round(tr(J), digits = 4),
		determinant = round(det(J), digits = 4), valori_proprii = round.(eigvals(J), digits = 4))
end

# ╔═╡ 5fbfc03c-d3d6-44a3-88f0-0bf535997de5
hint(md"a) ``J_{22} = 0.5\,\dfrac{I^*}{1 + I^*} - 0.2 = 0`` (exact condiția de echilibru), ``J_{12} = -\dfrac{I^*}{1 + I^*} < 0`` și ``J_{21} = 0.5\,\dfrac{R^*}{(1 + I^*)^2} > 0``. Deci ``\det J = -J_{12}J_{21} > 0``. b) ``K = 2``: ``\operatorname{tr} J \approx -0.067``, ``\lambda \approx -0.033 \pm 0.281i``: spirală stabilă. ``K = 3``: ``\operatorname{tr} J \approx 0.089``, ``\lambda \approx 0.044 \pm 0.302i``: spirală instabilă, înconjurată de ciclul limită din Cursul 6. c) ``\operatorname{tr} J < 0 \iff h'(I^*) < 0``, adică null-clina iepurilor coboară în ``I^*``: dreapta verticală ``I = 2/3`` taie cocoașa **la dreapta vîrfului**. ``h'(I) = 1 - \dfrac{1 + 2I}{K}``, deci ``h'(2/3) = 0 \iff K = 7/3``. Acolo cele două valori proprii complexe traversează axa imaginară: bifurcația Hopf.")

# ╔═╡ 5a0ee61d-1d90-43c2-9991-3431d7c6c657
md"""
**Exercițiul 4 (un model discret cu stadii și competiție).** Juvenilii ``J_n`` și adulții ``A_n`` ai unei specii satisfac
```math
J_{n+1} = \frac{b\,A_n}{1 + A_n}, \qquad A_{n+1} = 0.5\,J_n + 0.5\,A_n .
```
Producția de pui crește cu numărul de adulți, dar se saturează din cauza competiției pentru locuri de cuibărit (modelul Beverton–Holt din Cursul 4); jumătate dintre juvenili se maturizează și jumătate dintre adulți supraviețuiesc.

a) Găsiți echilibrele.

b) Arătați, cu condițiile lui Jury, că ``(0, 0)`` este stabil dacă și numai dacă ``b < 1``. Ce valoare proprie trece prin cercul unitate la ``b = 1`` și ce înseamnă acest lucru pentru populație?

c) Arătați că echilibrul nenul, cînd există, este stabil.
"""

# ╔═╡ 7498626b-add9-497b-9729-8a55b76c8897
hint(md"a) Din a doua ecuație ``A^* = J^*``; din prima ``1 + A^* = b``. Echilibrele: ``(0, 0)`` și, pentru ``b > 1``, ``(b - 1,\ b - 1)``. b) ``J(0, 0) = \begin{pmatrix} 0 & b \\ 0.5 & 0.5 \end{pmatrix}``, ``\operatorname{tr} = 0.5``, ``\det = -b/2``. Condițiile: ``b/2 < 1`` și ``0.5 < 1 - b/2``, adică ``b < 1``. La ``b = 1``, ``p(1) = 1 - \operatorname{tr} + \det = 0``, deci ``\lambda = 1``: latura din dreapta a triunghiului. Pentru ``b > 1`` populația mică crește și se instalează (bifurcație transcritică). c) Cu ``\partial J_{n+1}/\partial A = b/(1 + A^*)^2 = 1/b``: ``J(b - 1, b - 1) = \begin{pmatrix} 0 & 1/b \\ 0.5 & 0.5 \end{pmatrix}``, ``\operatorname{tr} = 0.5``, ``\det = -\frac{1}{2b}``. Pentru ``b > 1``: ``\lvert\det\rvert < 1/2 < 1`` și ``0.5 < 1 - \frac{1}{2b}``, adevărat. Echilibrul este stabil (de exemplu, pentru ``b = 3``, ``\lambda \approx 0.73`` și ``\lambda \approx -0.23``).")

# ╔═╡ 9834b2a9-c8f6-4e88-8380-41adfb2fb5ce
md"""
**Exercițiul 5 (de ce coexistă gazdele și parazitoizii?).** Modelul Nicholson–Bailey prezice că o gazdă și parazitoidul ei nu pot coexista stabil, deși în natură coexistența este frecventă. Propuneți mecanisme biologice care lipsesc din model și care ar putea stabiliza echilibrul. Pentru fiecare, spuneți ce termen al modelului s-ar modifica.
"""

# ╔═╡ 9472d284-885d-48fd-9226-16bb12473d43
hint(md"Cîteva mecanisme studiate în ecologie: (1) **dependența de densitate la gazde**: fără parazitoizi gazdele nu cresc nelimitat, ci ca în modelul Beverton–Holt sau Ricker (Cursul 4), deci factorul ``k`` se înlocuiește cu o funcție descrescătoare de ``H_n`` (Beddington, Free și Lawton, 1975); (2) **refugii**: o fracțiune din gazde este inaccesibilă parazitoizilor, deci o parte din gazde scapă oricum; (3) **atacuri agregate**: parazitoizii se concentrează pe unele petice, iar gazdele din celelalte petice scapă, deci ``e^{-aP_n}`` se înlocuiește cu o probabilitate de scăpare mai mare (May, 1978); (4) **structura spațială**: populațiile locale dispar, dar petecele goale sînt recolonizate (metapopulații; experimentul cu acarieni al lui Huffaker, 1958). Toate aceste mecanisme mută punctul ``(\operatorname{tr} J, \det J)`` în interiorul triunghiului de stabilitate, cel puțin pentru unele valori ale parametrilor.")

# ╔═╡ Cell order:
# ╟─a1b2c3d4-0000-4a00-8000-000000000000
# ╟─a1b2c3d4-0000-4a00-8000-000000000001
# ╟─c81c6216-4e23-46c4-b9b6-58d4e62fc7e3
# ╟─a1b2c3d4-0001-4a00-8000-000000000001
# ╟─aae349b8-26c8-4c42-8cb8-fa611ddeaf3c
# ╟─4868dbec-dd0c-4f40-b0af-cb71ca9dc698
# ╟─a1b2c3d4-0002-4a00-8000-000000000002
# ╟─65f55b39-d3d6-49ae-9ce2-b541c90d064d
# ╟─183bb2b5-fb19-4887-a535-409b441f2936
# ╟─91f7eb7c-c71e-4318-90dc-3bdadc99c26c
# ╟─a1b2c3d4-0003-4a00-8000-000000000003
# ╟─a1b2c3d4-0005-4a00-8000-000000000005
# ╟─a1b2c3d4-0006-4a00-8000-000000000006
# ╟─7579da9c-4c1c-40f9-9d6e-a464b6b1d068
# ╟─a1b2c3d4-0007-4a00-8000-000000000007
# ╟─b43e5544-211b-4331-8702-3ea6dd86cc55
# ╟─91924881-8271-4f71-9a74-ddfcd7798089
# ╟─7db5f3f0-b7d4-4235-ae9b-09877f9c7e29
# ╟─8a55514b-3674-43ad-9d8b-8d0f5de6ae17
# ╟─a1b2c3d4-0008-4a00-8000-000000000008
# ╟─a1b2c3d4-0016-4a00-8000-000000000016
# ╟─a1b2c3d4-0011-4a00-8000-000000000011
# ╟─a1b2c3d4-0013-4a00-8000-000000000013
# ╟─a1b2c3d4-0014-4a00-8000-000000000014
# ╟─474f0236-bfb7-4026-b919-cd310c6dbee9
# ╟─0ac1e6f2-5c29-46e7-9a0b-54ca8a5b7da5
# ╟─a3c9977b-6f27-431c-96c9-d840c0c5a45b
# ╟─a1b2c3d4-0018-4a00-8000-000000000018
# ╟─a1b2c3d4-0020-4a00-8000-000000000020
# ╟─a1b2c3d4-0021-4a00-8000-000000000021
# ╟─a8bf949b-2854-4ef0-94c2-b04cb0921c52
# ╟─a1b2c3d4-0022-4a00-8000-000000000022
# ╠═82f900b5-63a1-4bd5-85dc-748090e0edc8
# ╟─3e64bf3c-35a9-4231-a340-c99e90cc64b2
# ╟─241ed486-df96-4270-a98a-046dbaf73189
# ╟─0d7d8452-0d55-4cf9-bf23-d2df4d31b755
# ╟─a7f310d0-1a1f-418b-b67b-afb87fecdb53
# ╠═8a3594bc-9c59-413c-9f7b-d7dcd9079d00
# ╟─5fbfc03c-d3d6-44a3-88f0-0bf535997de5
# ╟─5a0ee61d-1d90-43c2-9991-3431d7c6c657
# ╟─7498626b-add9-497b-9729-8a55b76c8897
# ╟─9834b2a9-c8f6-4e88-8380-41adfb2fb5ce
# ╟─9472d284-885d-48fd-9226-16bb12473d43
