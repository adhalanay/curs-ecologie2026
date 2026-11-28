### A Pluto.jl notebook ###
# v1.0.4

#> [frontmatter]
#> title = "Cursul X"
#> description = "Sisteme conservative și bifurcații locale"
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

	# PNG, nu WGLMakie: WGLMakie încarcă figurile de pe localhost:9384, adresă la care browserul
	# nu ajunge prin JupyterHub. Figurile 3D se rotesc cu glisoarele „azimut” și „înclinare”.
	CairoMakie.activate!(type = "png", px_per_unit = 2)
	set_theme!(theme_minimal())
	TableOfContents()
end

# ╔═╡ a1b2c3d4-0000-4a00-8000-000000000001
WidthOverDocs()

# ╔═╡ ea11f477-efe7-4c83-b4d7-6f34a9aa5821
begin
	# un pas al metodei Runge–Kutta de ordinul 4 pentru u' = F(u) (Cursul 5)
	function rk4(F, u, h)
		k1 = F(u)
		k2 = F(u .+ h / 2 .* k1)
		k3 = F(u .+ h / 2 .* k2)
		k4 = F(u .+ h .* k3)
		u .+ h / 6 .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
	end

	# soluția sistemului u' = F(u) pe [0, T], de exemplu  t, (X, Y) = solutie(F, (1, 0), 20);
	# ne oprim dacă soluția iese din pătratul [-lim, lim]²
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

	# matricea Jacobiană a lui F în punctul x, aproximată prin diferențe centrale (Cursul 9)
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

	# graficul lui f și linia de fază a ecuației x' = f(x) (Cursul 3): săgeți verzi unde
	# x crește, roșii unde x scade; stabilitatea echilibrelor ech din semnul lui f'
	function linie_de_faza!(ax, f, ech, xmin, xmax)
		xs = range(xmin, xmax, length = 400)
		hlines!(ax, 0, color = :gray50)
		lines!(ax, xs, f.(xs), color = :royalblue, linewidth = 3)
		repere = sort([xmin; filter(e -> xmin < e < xmax, ech); xmax])
		for (p, q) in zip(repere[1:end-1], repere[2:end])
			s = sign(f((p + q) / 2))
			s == 0 && continue
			L = 0.5 * (q - p)
			arrows2d!(ax, [(p + q) / 2 - s * L / 2], [0.0], [s * L], [0.0],
				color = s > 0 ? :seagreen : :crimson, shaftwidth = 3, tipwidth = 14, tiplength = 12)
		end
		for e in filter(e -> xmin <= e <= xmax, ech)
			d = (f(e + 1e-6) - f(e - 1e-6)) / 2e-6
			echilibru!(ax, e, 0.0, abs(d) < 1e-8 ? nothing : d < 0)
		end
	end

	# o valoare proprie scrisă pe scurt: -0.20 sau, pentru o pereche complexă, -0.20 ± 0.98i
	fmtλ(z) = abs(imag(z)) < 1e-9 ? @sprintf("%.2f", real(z)) :
		@sprintf("%.2f ± %.2fi", real(z), abs(imag(z)))

	nothing
end

# ╔═╡ a1b2c3d4-0001-4a00-8000-000000000001
md"""
# 🌌 Cursul 10 — Sisteme conservative și bifurcații locale

**Durata estimată:** 100 minute
"""

# ╔═╡ d170bbd0-55ac-44ef-b4b4-325eccafdd71
md"""
## 🎯 Obiectivele lecției
1. Să recunoaștem **sistemele conservative** și să găsim o **constantă a mișcării**; să demonstrăm că echilibrul ``(1, 1)`` al rîșilor și iepurilor este un **centru** adevărat.
2. Să citim portretul de fază al unui sistem conservativ (pendulul) pe **suprafața** constantei mișcării: văile sînt centre, trecătorile sînt puncte șa, iar curbele de nivel care trec prin puncte șa sînt **separatoare**.
3. Să clasificăm **bifurcațiile locale** ale echilibrelor în timp continuu după valorile proprii: **șa-nod**, **transcritică**, **furcă** (pentru ``\lambda = 0``) și **Hopf** (pentru ``\lambda = \pm i\beta``), fiecare cu varianta ei **supercritică** sau **subcritică**.
4. Să recunoaștem bifurcațiile în timp discret pe laturile **triunghiului de stabilitate**: ``\lambda = 1``, **dublarea perioadei** (``\lambda = -1``) și **Neimark–Sacker** (``\lvert\lambda\rvert = 1``, ``\lambda`` complex), într-un model gazdă–parazitoid.
"""

# ╔═╡ 5d383576-4582-45f6-b54d-22ba59fb0131
md"""
## 🔁 0. Ce știm deja
* **Cursul 3:** ecuațiile ``x' = f(x)`` se pot uneori rezolva **separînd variabilele**. Echilibrul ``x^*`` este stabil dacă ``f'(x^*) < 0``; cînd ``f'(x^*) = 0`` criteriul nu decide.
* **Cursul 4:** în modelul logistic discret, ``x_{n+1} = r\,x_n(1 - x_n)``, echilibrul ``x^* = 1 - 1/r`` are ``f'(x^*) = 2 - r``. La ``r = 3`` derivata trece prin ``-1``, echilibrul devine instabil și apare un **ciclu de perioadă 2** (dublarea perioadei).
* **Cursul 5:** în modelul rîși–iepuri ``I' = I - R\,I``, ``R' = R\,I - R`` mărimea ``H(I, R) = I - \ln I + R - \ln R`` este **constantă** de-a lungul soluțiilor, iar traiectoriile sînt curbe închise. Metoda Euler nu păstrează ``H``.
* **Cursul 6:** oscilațiile rîșilor și iepurilor (un **centru**) depind de starea inițială și sînt **fragile**, spre deosebire de **ciclurile limită**. Am întîlnit bifurcațiile **transcritică** și **șa-nod** (pescuitul), **histerezisul** (comutatorul lac) și bifurcația **Hopf supercritică** (clarinetul, paradoxul îmbogățirii); varianta subcritică a rămas pentru azi.
* **Cursul 8:** pentru ``\mathbf{x}_{n+1} = M\mathbf{x}_n`` cu ``M`` de tip ``2 \times 2``, echilibrul ``\mathbf{0}`` este stabil dacă punctul ``(\operatorname{tr} M, \det M)`` este în **triunghiul de stabilitate**: ``\lvert\det M\rvert < 1`` și ``\lvert\operatorname{tr} M\rvert < 1 + \det M``. Valorile proprii complexe ``\lambda = r\,e^{\pm i\theta}`` produc o rotație cu unghiul ``\theta`` la fiecare pas.
* **Cursul 9:** **derivatele parțiale**, planul tangent ``\Delta z \approx \frac{\partial f}{\partial x}\,\Delta x + \frac{\partial f}{\partial y}\,\Delta y`` și **matricea Jacobiană**. Lîngă un echilibru hiperbolic liniarizarea decide tipul (Hartman–Grobman). Cînd ``\lambda = \pm i``, liniarizarea **nu decide**: sistemul ``r' = s\,r^3`` are aceeași liniarizare pentru orice ``s``, dar este o spirală stabilă, un centru sau o spirală instabilă după semnul lui ``s``. Stabilitatea se poate schimba **numai** cînd o valoare proprie traversează axa imaginară (timp continuu) sau cercul unitate (timp discret).

**Două întrebări pentru azi:**
1. 🦌 Liniarizarea nu poate decide dacă ``(1, 1)`` este un centru pentru rîși și iepuri. Ce alt argument avem?
2. 🎚️ În cîte feluri își poate pierde stabilitatea un echilibru cînd un parametru variază, și ce apare în locul lui?
"""

# ╔═╡ a1b2c3d4-0002-4a00-8000-000000000002
md"""
## ⚖️ 1. Sisteme conservative

### 1.1. Constante ale mișcării
Fie sistemul ``x' = f(x, y)``, ``y' = g(x, y)`` și o funcție ``H(x, y)``. Cum variază ``H`` de-a lungul unei soluții ``\big(x(t), y(t)\big)``? Împărțind formula planului tangent (Cursul 9) la ``\Delta t`` și făcînd ``\Delta t \to 0``, obținem **regula lanțului** pentru două variabile:
```math
\frac{d}{dt}H\big(x(t), y(t)\big) = \frac{\partial H}{\partial x}\,x' + \frac{\partial H}{\partial y}\,y' = \frac{\partial H}{\partial x}\,f + \frac{\partial H}{\partial y}\,g .
```

> ⚖️ Sistemul se numește **conservativ** dacă există o funcție ``H``, care nu este constantă pe nicio regiune a planului, astfel încît
> ```math
> \frac{\partial H}{\partial x}\,f + \frac{\partial H}{\partial y}\,g = 0 \quad \text{în orice punct.}
> ```
> ``H`` se numește **constantă a mișcării** (sau integrală primă). În mecanică ea este, de obicei, **energia**.

Dacă ``H`` este constantă de-a lungul soluțiilor, fiecare traiectorie rămîne pe o **curbă de nivel** ``H(x, y) = h``, ca o potecă ce merge mereu la aceeași altitudine pe o hartă topografică. Portretul de fază este deci **harta cu curbe de nivel** a suprafeței ``z = H(x, y)``.

> 📌 **Teoremă (centre în sisteme conservative).** Fie ``\mathbf{x}^*`` un echilibru izolat al unui sistem conservativ. Dacă ``\mathbf{x}^*`` este un punct de **minim** (sau de **maxim**) local strict al lui ``H``, atunci ``\mathbf{x}^*`` este un **centru**: toate traiectoriile din vecinătatea lui sînt curbe închise.

*De ce?* În jurul fundului unei văi curbele de nivel sînt curbe închise mici, care înconjoară ``\mathbf{x}^*``. O traiectorie nu își poate părăsi curba de nivel și nu se poate opri (pe curbă nu există echilibre), deci o parcurge și revine în punctul de plecare. Teorema nu folosește liniarizarea, deci funcționează exact în cazul în care Hartman–Grobman nu decide.

**O consecință importantă: un sistem conservativ nu are atractori.** Dacă toate traiectoriile dintr-o regiune ar converge spre un echilibru ``\mathbf{x}^*`` (sau spre un ciclu limită), atunci, cum ``H`` este constantă pe fiecare traiectorie și continuă, ar avea în toată regiunea valoarea ``H(\mathbf{x}^*)``: ``H`` ar fi constantă pe o regiune, ceea ce am exclus. Sistemele conservative nu pot avea spirale sau noduri stabile și nici cicluri limită; de aceea oscilațiile lor „țin minte” starea inițială (Cursul 6).
"""

# ╔═╡ a1b2c3d4-0003-4a00-8000-000000000003
md"""
### 1.2. Rîși și iepuri: centrul adevărat
Pentru ``I' = I - R\,I = I(1 - R)``, ``R' = R\,I - R = R(I - 1)``, găsim constanta mișcării separînd variabilele, ca în Cursul 3:
```math
\frac{dR}{dI} = \frac{R'}{I'} = \frac{R\,(I - 1)}{I\,(1 - R)}
\quad\Longrightarrow\quad
\frac{1 - R}{R}\,dR = \frac{I - 1}{I}\,dI
\quad\Longrightarrow\quad
\ln R - R = I - \ln I - C ,
```
adică ``H(I, R) = I - \ln I + R - \ln R`` este constantă. Verificare cu regula lanțului:
```math
\frac{dH}{dt} = \left(1 - \frac1I\right) I\,(1 - R) + \left(1 - \frac1R\right) R\,(I - 1) = (I - 1)(1 - R) + (R - 1)(I - 1) = 0 .
```
**Echilibrul ``(1, 1)`` este un minim strict.** Funcția ``h(x) = x - \ln x`` are ``h'(x) = 1 - 1/x``, care se anulează doar în ``x = 1``, și ``h''(x) = 1/x^2 > 0``: ``h`` are un singur minim, ``h(1) = 1``. Cum ``H(I, R) = h(I) + h(R) \ge 2``, cu egalitate numai în ``(1, 1)``, echilibrul este un minim strict al lui ``H``. Conform teoremei, ``(1, 1)`` este un **centru**: am demonstrat ce liniarizarea din Cursul 9 lăsa nedecis. Mai mult, ``h(x) \to \infty`` cînd ``x \to 0`` sau ``x \to \infty``, deci **toate** curbele de nivel din cadranul pozitiv sînt închise.

### 🎛️ Experimentați
În stînga, suprafața ``z = H(I, R)``: o vale cu fundul în ``(1, 1)``. Traiectoria pornește din ``(I_0, 1)``; curba roșie este traiectoria ridicată la înălțimea ``H(I_0, 1)``, iar umbra ei punctată este traiectoria din planul fazelor. Rotiți suprafața cu glisoarele; cu azimutul ``270°`` și înclinarea ``90°`` o priviți de sus, orientată ca planul fazelor.

Iepuri la început ``I_0``: $(@bind I0_lv PlutoUI.Slider(1.2:0.1:3.5, show_value=true, default=2.0))

Azimut: $(@bind az_lv PlutoUI.Slider(0:15:345, show_value=true, default=240))° ``\quad`` Înclinare: $(@bind el_lv PlutoUI.Slider(0:5:90, show_value=true, default=30))°
"""

# ╔═╡ a1b2c3d4-0004-4a00-8000-000000000004
let
	H(I, R) = I - log(I) + R - log(R)
	lv(u) = (u[1] * (1 - u[2]), u[2] * (u[1] - 1))
	T = 30.0
	t, (I, R) = solutie(lv, (I0_lv, 1.0), T)
	h0 = H(I0_lv, 1.0)
	zmin, zmax = 2.0, 6.0

	xs = LinRange(0.2, 4.5, 80)
	ys = LinRange(0.2, 4.5, 80)
	Z = [H(x, y) for x in xs, y in ys]

	fig = Figure(size = (1200, 560))
	ax1 = Axis3(fig[1, 1], title = @sprintf("Suprafața z = H(I, R); traiectoria la nivelul h = %.3f", h0),
		xlabel = "Iepuri (I)", ylabel = "Rîși (R)", zlabel = "H",
		azimuth = deg2rad(az_lv), elevation = deg2rad(el_lv),
		limits = (0, 4.5, 0, 4.5, zmin, zmax), aspect = (1, 1, 0.7))
	surface!(ax1, xs, ys, Z, colormap = :viridis, alpha = 0.75)
	contour!(ax1, xs, ys, Z, levels = 2.1:0.3:4.8, color = :gray50,
		transformation = (:xy, zmin))
	lines!(ax1, I, R, fill(zmin, length(I)), color = :crimson, linestyle = :dash, linewidth = 2)
	lines!(ax1, I, R, fill(h0, length(I)), color = :crimson, linewidth = 4)
	scatter!(ax1, [1.0], [1.0], [2.0], color = :gray60, strokewidth = 2, markersize = 14)

	ax2 = Axis(fig[1, 2], title = "Planul fazelor: curbele de nivel ale lui H",
		subtitle = @sprintf("H la t = 0: %.6f;  H la t = %d: %.6f (RK4)", h0, T, H(I[end], R[end])),
		xlabel = "Iepuri (I)", ylabel = "Rîși (R)", aspect = 1, limits = (0, 4.5, 0, 4.5))
	contour!(ax2, xs, ys, Z, levels = 2.1:0.3:4.8, color = :gray60)
	lines!(ax2, I, R, color = :crimson, linewidth = 3)
	scatter!(ax2, [I0_lv], [1.0], color = :crimson, marker = :star5, markersize = 18)
	echilibru!(ax2, 1, 1, nothing)
	text!(ax2, 1, 1, text = "centru", align = (:left, :top), offset = (10, -6), fontsize = 15)
	fig
end

# ╔═╡ bd585dfd-48d8-4133-9845-456c4540bf4a
md"""
### 🤔 Ce am observat?
* Curba roșie rămîne la **aceeași înălțime** pe suprafață: traiectoria este o curbă de nivel a lui ``H``. Privită de sus (azimut ``270°``, înclinare ``90°``), suprafața cu curbele ei de nivel este chiar portretul de fază din dreapta.
* Cu cît ``I_0`` este mai mare, cu atît nivelul ``h`` este mai mare și orbita mai largă: **amplitudinea oscilațiilor este dictată de starea inițială**, cum am văzut în Cursul 6.
* Metoda RK4 păstrează ``H`` cu cinci-șase zecimale; metoda Euler din Cursul 5 urca încet pe pereții văii (spirala spre exterior).

### 1.3. Pendulul: centre, puncte șa și separatoare
Un pendul fără frecare, cu unghiul ``\theta`` față de verticală și viteza unghiulară ``\omega``, satisface (în unități în care ``g/L = 1``)
```math
\begin{aligned}
\theta' &= \omega \\
\omega' &= -\sin\theta .
\end{aligned}
```
Pentru unghiuri mici ``\sin\theta \approx \theta`` și regăsim arcul fără frecare din Cursul 5. Energia (cinetică plus potențială) este
```math
E(\theta, \omega) = \frac12\,\omega^2 - \cos\theta,
\qquad
\frac{dE}{dt} = \omega\,\omega' + \sin\theta\,\theta' = -\omega\sin\theta + \omega\sin\theta = 0 .
```
Echilibrele sînt ``\omega = 0``, ``\sin\theta = 0``: ``\theta = 0`` (pendulul atîrnă) și ``\theta = \pm\pi`` (pendulul stă vertical în sus; ``-\pi`` și ``\pi`` sînt aceeași poziție).
* În ``(0, 0)``, ``E = -1`` este un **minim strict**: echilibrul este un **centru**.
* În ``(\pm\pi, 0)``, ``E = 1``. Pe direcția ``\theta`` energia scade, pe direcția ``\omega`` crește: nu este nici minim, nici maxim, ci un **punct șa al suprafeței** (forma unei șei de cal sau a unei trecători între doi munți). Echilibrul este un **punct șa** al sistemului: ``J(\pi, 0) = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}``, cu ``\lambda = \pm 1``. De aici vine numele de „punct șa”.

Curbele de nivel ale lui ``E`` sînt de trei feluri:
* ``E < 1``: curbe închise în jurul lui ``(0, 0)``, adică **oscilații**;
* ``E > 1``: curbe deasupra și dedesubtul echilibrelor: pendulul trece peste punctul cel mai înalt și se **rotește** mereu în același sens;
* ``E = 1``: **separatoarea**, formată din traiectorii care pleacă din punctul șa ``(-\pi, 0)`` și ajung în punctul șa ``(\pi, 0)`` după un timp infinit. O traiectorie care unește două echilibre diferite se numește **orbită heteroclinică**. Cum ``\theta = -\pi`` și ``\theta = \pi`` sînt aceeași poziție a pendulului, acesta pleacă din poziția verticală și revine în ea: pentru pendul (pe cerc) separatoarea este o **orbită homoclinică**.

### 🎛️ Experimentați
Pendulul pornește din poziția de echilibru, ``\theta = 0``, cu viteza ``\omega_0``, deci ``E = \frac12\,\omega_0^2 - 1``. Separatoarea corespunde lui ``\omega_0 = 2``.

Viteza inițială ``\omega_0``: $(@bind ω0_p PlutoUI.Slider(0.25:0.25:3.0, show_value=true, default=1.5))

Azimut: $(@bind az_p PlutoUI.Slider(0:15:345, show_value=true, default=300))° ``\quad`` Înclinare: $(@bind el_p PlutoUI.Slider(0:5:90, show_value=true, default=35))°
"""

# ╔═╡ a1b2c3d4-0006-4a00-8000-000000000006
let
	E(θ, ω) = ω^2 / 2 - cos(θ)
	pend(u) = (u[2], -sin(u[1]))
	T = 20.0
	if ω0_p == 2.0
		# pe separatoare folosim soluția exactă θ(t) = 4 arctg(eᵗ) − π, ω(t) = 2/ch(t):
		# soluția numerică s-ar îndepărta de punctul șa, din cauza erorilor de rotunjire
		t = collect(0:0.01:T)
		Θ, Ω = 4 .* atan.(exp.(t)) .- π, 2 ./ cosh.(t)
	else
		t, (Θ, Ω) = solutie(pend, (0.0, ω0_p), T)
	end
	E0 = E(0.0, ω0_p)

	# perioada: între două treceri prin θ = 0 în sus (oscilație) sau timpul unei ture (rotație)
	sus = [t[k] for k in 2:length(t) if Θ[k-1] < 0 <= Θ[k]]
	k2π = findfirst(>=(2π), Θ)
	descriere = ω0_p == 2.0 ? "E = 1: separatoarea, pendulul urcă spre verticală fără să ajungă vreodată acolo" :
		E0 < 1 ? @sprintf("E = %.2f < 1: oscilație, perioada ≈ %.2f", E0, length(sus) >= 1 ? sus[1] : NaN) :
		@sprintf("E = %.2f > 1: rotație, o tură durează ≈ %.2f", E0, isnothing(k2π) ? NaN : t[k2π])

	# θ readus în [−2π, 2π), cu întreruperi la salturi (pentru rotații)
	Θw = mod.(Θ .+ 2π, 4π) .- 2π
	Xw, Yw = Float64[], Float64[]
	for k in eachindex(Θw)
		k > 1 && abs(Θw[k] - Θw[k-1]) > π && (push!(Xw, NaN); push!(Yw, NaN))
		push!(Xw, Θw[k]); push!(Yw, Ω[k])
	end

	xs = LinRange(-2π, 2π, 120)
	ys = LinRange(-3, 3, 80)
	Z = [E(x, y) for x in xs, y in ys]
	zmin, zmax = -1.0, 5.5

	fig = Figure(size = (1250, 800))
	ax1 = Axis3(fig[1, 1], title = "Energia z = E(θ, ω): văi = centre, trecători = puncte șa",
		xlabel = "Unghiul (θ)", ylabel = "Viteza (ω)", zlabel = "E",
		azimuth = deg2rad(az_p), elevation = deg2rad(el_p),
		limits = (-2π, 2π, -3, 3, zmin, zmax), aspect = (2, 1, 0.6))
	surface!(ax1, xs, ys, Z, colormap = :viridis, alpha = 0.75)
	contour!(ax1, xs, ys, Z, levels = [-0.5, 0, 0.5, 1, 1.5, 2, 2.5], color = :gray50,
		transformation = (:xy, zmin))
	lines!(ax1, Xw, Yw, fill(zmin, length(Xw)), color = :crimson, linestyle = :dash, linewidth = 2)
	lines!(ax1, Xw, Yw, fill(E0, length(Xw)), color = :crimson, linewidth = 4)
	scatter!(ax1, [-2π, 0, 2π], [0, 0, 0], [-1, -1, -1], color = :black, markersize = 12)
	scatter!(ax1, [-π, π], [0, 0], [1, 1], color = :white, strokewidth = 2, markersize = 12)

	ax2 = Axis(fig[1, 2], title = "Planul fazelor", subtitle = descriere,
		xlabel = "Unghiul (θ)", ylabel = "Viteza (ω)", limits = (-7, 7, -3, 3))
	contour!(ax2, xs, ys, Z, levels = [-0.5, 0, 0.5, 1.5, 2, 2.5], color = :gray65)
	sep = LinRange(-2π, 2π, 400)
	for s in (1, -1)
		lines!(ax2, sep, s .* 2 .* abs.(cos.(sep ./ 2)), color = :black, linewidth = 2.5,
			label = s == 1 ? "separatoarea (E = 1)" : nothing)
	end
	lines!(ax2, Xw, Yw, color = :crimson, linewidth = 3)
	for θc in (-2π, 0, 2π)
		echilibru!(ax2, θc, 0, nothing)
	end
	for θs in (-π, π)
		echilibru!(ax2, θs, 0, false)
	end
	axislegend(ax2, position = :rt, backgroundcolor = (:white, 0.85))

	ax3 = Axis(fig[2, 1:2], title = "Unghiul în timp", xlabel = "Timp (t)", ylabel = "θ(t)",
		limits = (0, T, nothing, nothing))
	hlines!(ax3, [-π, π], color = :gray60, linestyle = :dash)
	lines!(ax3, t, Θ, color = :crimson, linewidth = 2.5)
	rowsize!(fig.layout, 2, Relative(0.28))
	fig
end

# ╔═╡ 2af21502-5218-48de-9b45-460037d4cd66
md"""
### 🤔 Ce am observat?
* Pentru ``\omega_0 < 2`` pendulul oscilează în jurul lui ``(0, 0)``: un centru, fundul unei văi. Pentru oscilații mici perioada este ``\approx 2\pi \approx 6.28``, ca la arcul fără frecare; spre deosebire de arc, ea **crește** cu amplitudinea și tinde la infinit cînd ``\omega_0 \to 2``.
* Pentru ``\omega_0 > 2`` pendulul trece peste vîrf și se rotește: ``\theta`` crește la nesfîrșit.
* Pentru ``\omega_0 = 2`` pendulul urcă spre poziția verticală din ce în ce mai încet: separatoarea desparte două comportamente calitativ diferite, ca separatoarea dintre bazinele de atracție din competiția căprioare–elani (Cursurile 5 și 9). Spre deosebire de acolo, aici nimic nu este atras: un sistem conservativ nu are atractori.
* Rotiți suprafața: punctele șa ale sistemului sînt exact **trecătorile** dintre văi.

> 🧭 **Funcții Liapunov.** Dacă în loc să rămînă constantă, o funcție ``V`` **scade** de-a lungul traiectoriilor (``dV/dt \le 0``) și are un minim strict în ``\mathbf{x}^*``, atunci traiectoriile pot doar să coboare în vale: ``\mathbf{x}^*`` este **stabil** (A. M. Liapunov, 1892). ``V`` se numește **funcție Liapunov**. Exemple: pendulul cu frecare, ``\omega' = -\sin\theta - c\,\omega``, are ``E' = -c\,\omega^2 \le 0``; clarinetul cu ``\mu = 0`` are ``E' = -v^4 \le 0`` (Cursul 9). Metoda decide stabilitatea și acolo unde liniarizarea nu decide (Exercițiul 2).

### ✅ Verificare rapidă
Considerăm sistemul ``x' = y``, ``y' = x - x^3`` (o bilă care se rostogolește fără frecare într-un relief cu două văi).
1. Arătați că ``H(x, y) = \frac12\,y^2 - \frac12\,x^2 + \frac14\,x^4`` este o constantă a mișcării.
2. Găsiți echilibrele și stabiliți tipul fiecăruia cu ajutorul lui ``H``. Ce ar fi spus liniarizarea?
"""

# ╔═╡ 360d07c7-1eb0-4c02-a936-f9c47c969443
hint(md"1. ``\dfrac{dH}{dt} = y\,y' + (-x + x^3)\,x' = y\,(x - x^3) + (x^3 - x)\,y = 0``. 2. Din ``y = 0`` și ``x - x^3 = 0``: echilibrele ``(0, 0)`` și ``(\pm 1, 0)``. Funcția ``-\frac12 x^2 + \frac14 x^4`` are un maxim în ``0`` și minime în ``\pm 1`` (valoarea ``-\frac14``), iar ``\frac12 y^2`` are un minim în ``0``. Deci ``(0, 0)`` este un punct șa al suprafeței, adică un **punct șa** al sistemului (``J = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}``, ``\lambda = \pm 1``), iar ``(\pm 1, 0)`` sînt minime stricte, adică **centre**. Liniarizarea în ``(\pm 1, 0)`` dă ``J = \begin{pmatrix} 0 & 1 \\ -2 & 0 \end{pmatrix}``, cu ``\lambda = \pm i\sqrt2``: singură, ea **nu ar fi decis**. Curba de nivel ``H = 0`` trece prin punctul șa și formează un „opt”: două orbite homoclinice, fiecare înconjurînd cîte un centru.")

# ╔═╡ a1b2c3d4-0011-4a00-8000-000000000011
md"""
## 🦋 2. Bifurcațiile locale ale echilibrelor
În Cursul 9 am văzut că stabilitatea unui echilibru se poate schimba numai cînd o valoare proprie a lui ``J`` traversează axa imaginară. Dacă variem **un singur** parametru ``\mu``, aceasta se întîmplă, în mod tipic, în unul din două feluri: o valoare proprie **reală** trece prin ``0``, sau o pereche de valori proprii **complexe** ``\alpha \pm i\beta`` trece prin ``\alpha = 0``. Bifurcațiile se numesc **locale**, pentru că se petrec într-o vecinătate mică a echilibrului.

În momentul bifurcației toate celelalte valori proprii au ``\operatorname{Re}\lambda < 0``: pe acele direcții traiectoriile sînt atrase rapid, iar tot ce este interesant se petrece pe direcția valorii proprii critice. Problema se reduce la **o** ecuație (pentru ``\lambda = 0``) sau la **două** (pentru ``\lambda = \pm i\beta``). Cea mai simplă ecuație care prezintă o bifurcație dată se numește **forma ei normală**: lîngă bifurcație, orice sistem arată ca forma normală, după o schimbare de coordonate.

### 2.1. O valoare proprie trece prin zero
| Bifurcația | Forma normală | Echilibrele | Ce se întîmplă cînd ``\mu`` crește prin ``0`` | Exemple |
| :--- | :---: | :---: | :--- | :--- |
| **șa-nod** | ``x' = \mu - x^2`` | ``\pm\sqrt{\mu}`` (``\mu \ge 0``) | apar (sau, invers, dispar) două echilibre: unul stabil și unul instabil | pescuitul cu cotă, comutatorul lac (Cursul 6) |
| **transcritică** | ``x' = \mu x - x^2`` | ``0`` și ``\mu`` | două echilibre se ciocnesc și **își schimbă stabilitatea** | pescuitul cu efort (Cursul 6), invazia unei specii (Cursul 9) |
| **furcă supercritică** | ``x' = \mu x - x^3`` | ``0`` și ``\pm\sqrt{\mu}`` (``\mu \ge 0``) | echilibrul ``0`` devine instabil și dă naștere la **două** echilibre stabile, simetrice | alegerea între două variante identice |
| **furcă subcritică** | ``x' = \mu x + x^3`` | ``0`` și ``\pm\sqrt{-\mu}`` (``\mu \le 0``) | două echilibre instabile se strîng pe ``0``, care devine instabil; în apropiere nu mai rămîne nicio stare stabilă | salturi bruște |

Valoarea proprie a fiecărui echilibru este ``f'(x^*)``. De exemplu, pentru bifurcația transcritică ``f'(x) = \mu - 2x``, deci ``f'(0) = \mu`` și ``f'(\mu) = -\mu``: cînd ``\mu`` trece prin ``0``, cele două valori proprii trec prin ``0`` în sensuri opuse, de unde schimbul de stabilitate.

Bifurcația **furcă** (în engleză *pitchfork*, „furcă de fîn”, după forma diagramei; se mai numește și „trident”) apare în sistemele **simetrice**: ecuațiile nu se schimbă dacă înlocuim ``x`` cu ``-x``. Un exemplu din biologie: furnicile argentiniene care ajung la hrană pe două poduri identice ajung, după un timp, să folosească aproape toate **același** pod, ales la întîmplare (Deneubourg și colaboratorii, 1990): simetria dintre cele două variante se rupe.

### 🎛️ Experimentați
În stînga, linia de fază a formei normale (Cursul 3). La mijloc, diagrama de bifurcație (linie continuă: echilibre stabile; punctată: instabile). În dreapta, aceeași ecuație într-un sistem din plan, ``x' = f(x)``, ``y' = -y``: direcția ``y`` adaugă valoarea proprie ``-1``.

Bifurcația: $(@bind tip_loc PlutoUI.Select(["șa-nod", "transcritică", "furcă supercritică", "furcă subcritică"]))
``\quad`` Parametrul ``\mu``: $(@bind μ_loc PlutoUI.Slider(-0.5:0.05:0.5, show_value=true, default=0.2))
"""

# ╔═╡ a1b2c3d4-0013-4a00-8000-000000000013
let
	μ = abs(μ_loc) < 1e-9 ? 0.0 : μ_loc
	rad(z) = sqrt(max(z, 0.0))
	# forma normală, echilibrele pentru μ dat și ramurile diagramei: (x*(μ), μ_min, μ_max, stabil)
	f, ech, ramuri, ecuatie = if tip_loc == "șa-nod"
		(x -> μ - x^2), (μ >= 0 ? unique([-rad(μ), rad(μ)] .+ 0.0) : Float64[]),
		[(m -> rad(m), 0, 0.5, true), (m -> -rad(m), 0, 0.5, false)], "x' = μ − x²"
	elseif tip_loc == "transcritică"
		(x -> μ * x - x^2), unique([0.0, μ] .+ 0.0),
		[(m -> 0.0, -0.5, 0, true), (m -> 0.0, 0, 0.5, false), (m -> m, -0.5, 0, false),
			(m -> m, 0, 0.5, true)], "x' = μx − x²"
	elseif tip_loc == "furcă supercritică"
		(x -> μ * x - x^3), unique([0.0, -rad(μ), rad(μ)] .+ 0.0),
		[(m -> 0.0, -0.5, 0, true), (m -> 0.0, 0, 0.5, false), (m -> rad(m), 0, 0.5, true),
			(m -> -rad(m), 0, 0.5, true)], "x' = μx − x³"
	else
		(x -> μ * x + x^3), unique([0.0, -rad(-μ), rad(-μ)] .+ 0.0),
		[(m -> 0.0, -0.5, 0, true), (m -> 0.0, 0, 0.5, false), (m -> rad(-m), -0.5, 0, false),
			(m -> -rad(-m), -0.5, 0, false)], "x' = μx + x³"
	end
	df(x) = (f(x + 1e-6) - f(x - 1e-6)) / 2e-6
	valori = isempty(ech) ? "nu există echilibre" :
		"f'(x*) = " * join([@sprintf("%.2f", df(e) + 0.0) for e in sort(ech)], ",  ")

	fig = Figure(size = (1300, 450))
	xmax = 1.0
	ax1 = Axis(fig[1, 1], title = "Linia de fază:  " * ecuatie, subtitle = "μ = $μ;  " * valori,
		xlabel = "x", ylabel = "x'", limits = (-xmax, xmax, -0.8, 0.8))
	linie_de_faza!(ax1, f, ech, -xmax, xmax)

	ax2 = Axis(fig[1, 2], title = "Diagrama de bifurcație: " * tip_loc,
		subtitle = "continuu: stabil;  punctat: instabil", xlabel = "μ", ylabel = "Echilibrele x*",
		limits = (-0.5, 0.5, -xmax, xmax))
	for (x, a, b, stabil) in ramuri
		ms = range(a, b, length = 200)
		lines!(ax2, ms, x.(ms), color = :black, linewidth = stabil ? 3 : 2,
			linestyle = stabil ? :solid : :dash)
	end
	vlines!(ax2, μ, color = :darkorange, linewidth = 2)
	for e in ech
		d = df(e)
		echilibru!(ax2, μ, e, abs(d) < 1e-8 ? nothing : d < 0)
	end

	ax3 = Axis(fig[1, 3], title = "În plan: x' = f(x),  y' = −y", subtitle = "nod stabil (negru), punct șa (alb)",
		xlabel = "x", ylabel = "y", aspect = 1, limits = (-xmax, xmax, -xmax, xmax))
	cimp!(ax3, u -> (f(u[1]), -u[2]), (-xmax, xmax), (-xmax, xmax), densitate = 0.9)
	for e in ech
		d = df(e)
		echilibru!(ax3, e, 0, abs(d) < 1e-8 ? nothing : d < 0)
	end
	fig
end

# ╔═╡ ff07d7b4-df2e-4ddf-9c8e-50a15e84237b
md"""
### 🤔 Ce am observat?
* În toate cele patru cazuri, la ``\mu = 0`` echilibrul care bifurcă are ``f'(x^*) = 0``: liniarizarea nu decide, iar pe linia de fază echilibrul este stabil doar dintr-o parte (șa-nod, transcritică) sau atrage foarte încet (furcă). Lîngă ``\mu = 0`` revenirea la echilibru este lentă: **încetinirea critică** din Cursul 6.
* **Șa-nod:** în plan se ciocnesc un **nod** stabil și un **punct șa**, de unde și numele. Pentru ``\mu < 0`` nu mai există echilibre: toate traiectoriile pleacă spre stînga (prăbușirea stocului de pești din Cursul 6).
* **Transcritică:** numărul echilibrelor rămîne ``2`` (în afară de ``\mu = 0``), dar ele își schimbă stabilitatea.
* **Furcă supercritică:** cele două echilibre noi pornesc din ``0`` și se depărtează treptat, ca ``\pm\sqrt{\mu}``; sistemul alege una dintre ele după semnul perturbației inițiale.
* **Furcă subcritică:** pentru ``\mu > 0`` nu mai există nicio stare stabilă lîngă ``0``, iar sistemul pleacă departe. Într-un model complet el ajunge la o altă stare, îndepărtată, ca la comutatorul lac, iar revenirea cere o scădere mult mai mare a parametrului (histerezis).

Bifurcațiile **supercritice** sînt „blînde”: noua stare stabilă pornește chiar din vechiul echilibru. Bifurcațiile **subcritice** (și șa-nod) sînt „periculoase”: starea sistemului sare brusc, iar saltul nu se anulează simplu, readucînd parametrul la valoarea anterioară.

### ✅ Verificare rapidă
1. Pentru ``x' = \mu x - x^3`` calculați ``f'(0)`` și ``f'(\pm\sqrt\mu)`` și verificați stabilitatea echilibrelor de pe diagramă.
2. Pescuitul cu cotă din Cursul 6, ``x' = 0.5\,x\left(1 - \dfrac{x}{100}\right) - H``, are bifurcația șa-nod la ``H = 12.5``, în ``x^* = 50``. Verificați că acolo ``f'(x^*) = 0``.
"""

# ╔═╡ 90616517-27d9-4dde-b006-909860808044
hint(md"1. ``f'(x) = \mu - 3x^2``, deci ``f'(0) = \mu`` (stabil pentru ``\mu < 0``, instabil pentru ``\mu > 0``) și ``f'(\pm\sqrt\mu) = \mu - 3\mu = -2\mu < 0`` pentru ``\mu > 0``: cele două echilibre noi sînt stabile. 2. ``f'(x) = 0.5 - 0.01\,x``, deci ``f'(50) = 0``. În general, la o bifurcație șa-nod echilibrul este dublu: graficul lui ``f`` atinge axa ``Ox`` (tangent), deci ``f(x^*) = 0`` și ``f'(x^*) = 0`` simultan.")

# ╔═╡ a1b2c3d4-0007-4a00-8000-000000000007
md"""
### 2.2. O pereche de valori proprii traversează axa imaginară: bifurcația Hopf
Forma normală a bifurcației Hopf se scrie cel mai simplu în **coordonate polare** (``r`` = distanța pînă la echilibru, ``\varphi`` = unghiul):
```math
r' = \mu\,r + a\,r^3, \qquad \varphi' = 1 .
```
Echilibrul este ``r = 0``; ciclurile limită sînt cercurile ``r = `` const. pe care ``r' = 0``. Este exact sistemul din secțiunea 3.1 a Cursului 9 (acolo ``\mu = 0`` și ``a = s``), la care am adăugat parametrul ``\mu``.
* **Hopf supercritică** (``a < 0``, aici ``a = -1``): ``r' = \mu\,r - r^3``. Pentru ``\mu > 0`` apare ciclul limită **stabil** ``r = \sqrt{\mu}``, a cărui amplitudine pornește de la ``0``. Este bifurcația clarinetului și a paradoxului îmbogățirii (Cursul 6).
* **Hopf subcritică** (``a > 0``): ``r' = \mu\,r + r^3 - r^5`` (termenul ``-r^5`` împiedică soluțiile să plece la infinit). Ciclurile limită sînt soluțiile lui ``\mu + r^2 - r^4 = 0``:
```math
r_{\pm}^2 = \frac{1 \pm \sqrt{1 + 4\mu}}{2} .
```
Pentru ``-\frac14 < \mu < 0`` există **două** cicluri: unul mic, **instabil** (``r_-``), și unul mare, **stabil** (``r_+``). Pentru ``\mu > 0`` rămîne doar ciclul mare, cu ``r_+ > 1``. La ``\mu = -\frac14`` cele două cicluri se ciocnesc și dispar: o bifurcație **șa-nod a ciclurilor**.

În coordonate carteziene, cu ``g(\rho) = -\rho`` (supercritică) sau ``g(\rho) = \rho - \rho^2`` (subcritică),
```math
\begin{aligned}
x' &= \mu\,x - y + x\,g(x^2 + y^2) \\
y' &= x + \mu\,y + y\,g(x^2 + y^2) ,
\end{aligned}
\qquad
J(0, 0) = \begin{pmatrix} \mu & -1 \\ 1 & \mu \end{pmatrix}, \quad \lambda = \mu \pm i .
```
Cele două variante au **aceeași** liniarizare: cînd ``\mu`` trece prin ``0``, valorile proprii traversează axa imaginară. Diferența o fac doar termenii neliniari.

### 🎛️ Experimentați
În stînga, valorile proprii ale lui ``J(0, 0)``. La mijloc, două traiectorii: una pornește lîngă echilibru, din ``(0.05, 0)`` (mov), cealaltă din ``(1.3, 0)`` (portocaliu); ciclurile limită sînt desenate cu negru (continuu: stabil; punctat: instabil). În dreapta, diagrama de bifurcație: amplitudinea ``r`` a ciclurilor în funcție de ``\mu``.

Varianta: $(@bind tip_hopf PlutoUI.Select(["supercritică", "subcritică"]))
``\quad`` Parametrul ``\mu``: $(@bind μ_hopf PlutoUI.Slider(-0.4:0.05:0.4, show_value=true, default=-0.15))
"""

# ╔═╡ a1b2c3d4-0009-4a00-8000-000000000009
let
	μ = abs(μ_hopf) < 1e-9 ? 0.0 : μ_hopf
	super = tip_hopf == "supercritică"
	g(ρ) = super ? -ρ : ρ - ρ^2
	F(u) = (μ * u[1] - u[2] + u[1] * g(u[1]^2 + u[2]^2), u[1] + μ * u[2] + u[2] * g(u[1]^2 + u[2]^2))
	λ = eigvals([μ -1.0; 1.0 μ])

	# ciclurile limită pentru μ dat: (raza, stabil)
	rp(m) = sqrt((1 + sqrt(1 + 4m)) / 2)
	rm(m) = sqrt(max((1 - sqrt(1 + 4m)) / 2, 0.0))
	cicluri = super ? (μ > 0 ? [(sqrt(μ), true)] : []) :
		[(μ >= -0.25 ? [(rp(μ), true)] : []); (-0.25 <= μ < 0 ? [(rm(μ), false)] : [])]

	T = 100.0
	_, (X1, Y1) = solutie(F, (0.05, 0.0), T; h = 0.02)
	_, (X2, Y2) = solutie(F, (1.3, 0.0), T; h = 0.02)
	descriere = super ? (μ < 0 ? "spirală stabilă, niciun ciclu" : μ == 0 ? "spirală stabilă lentă (Cursul 9)" :
		"spirală instabilă, ciclu limită stabil r = √μ") :
		(μ < -0.25 ? "spirală stabilă, niciun ciclu" : μ < 0 ? "echilibru stabil și ciclu mare stabil: bistabilitate" :
		"echilibru instabil, ciclu mare stabil")

	fig = Figure(size = (1300, 470))
	ax1 = Axis(fig[1, 1], title = "Valorile proprii ale lui J(0, 0)",
		subtitle = "λ = " * join(unique(fmtλ.(λ)), ",  "), xlabel = "Re λ", ylabel = "Im λ",
		aspect = 1, limits = (-0.6, 0.6, -1.4, 1.4))
	poly!(ax1, Rect2f(-0.6, -1.4, 0.6, 2.8), color = (:seagreen, 0.12))
	hlines!(ax1, 0, color = :gray70)
	vlines!(ax1, 0, color = :black, linewidth = 1.5)
	scatter!(ax1, real.(λ), imag.(λ), color = :crimson, markersize = 16)

	ax2 = Axis(fig[1, 2], title = "Hopf " * tip_hopf * ", μ = $μ", subtitle = descriere,
		xlabel = "x", ylabel = "y", aspect = 1, limits = (-1.6, 1.6, -1.6, 1.6))
	cimp!(ax2, F, (-1.6, 1.6), (-1.6, 1.6), densitate = 0.7)
	lines!(ax2, X2, Y2, color = :darkorange, linewidth = 1.5)
	lines!(ax2, X1, Y1, color = :purple, linewidth = 1.5)
	φ = range(0, 2π, length = 200)
	for (r, stabil) in cicluri
		lines!(ax2, r .* cos.(φ), r .* sin.(φ), color = :black, linewidth = stabil ? 3.5 : 2.5,
			linestyle = stabil ? :solid : :dash)
	end
	echilibru!(ax2, 0, 0, μ < 0 ? true : μ > 0 ? false : super ? true : false)

	ax3 = Axis(fig[1, 3], title = "Diagrama de bifurcație",
		subtitle = "amplitudinea ciclurilor (continuu: stabil; punctat: instabil)",
		xlabel = "μ", ylabel = "r", limits = (-0.4, 0.4, -0.05, 1.3))
	lines!(ax3, [-0.4, 0], [0, 0], color = :black, linewidth = 3)
	lines!(ax3, [0, 0.4], [0, 0], color = :black, linewidth = 2, linestyle = :dash)
	if super
		ms = range(0, 0.4, length = 200)
		lines!(ax3, ms, sqrt.(ms), color = :black, linewidth = 3)
	else
		ms = range(-0.25, 0.4, length = 300)
		lines!(ax3, ms, rp.(ms), color = :black, linewidth = 3)
		ms = range(-0.25, 0, length = 200)
		lines!(ax3, ms, rm.(ms), color = :black, linewidth = 2, linestyle = :dash)
	end
	vlines!(ax3, μ, color = :darkorange, linewidth = 2)
	for (r, stabil) in cicluri
		scatter!(ax3, [μ], [r], color = stabil ? :black : :white, strokewidth = 2, markersize = 14)
	end
	colsize!(fig.layout, 1, Relative(0.22))
	fig
end

# ╔═╡ 834eb4dc-9554-4d56-9896-2aed834a873d
md"""
### 🤔 Ce am observat?
* În ambele variante echilibrul își pierde stabilitatea la ``\mu = 0``, cînd valorile proprii ``\mu \pm i`` traversează axa imaginară. Liniarizarea nu poate deosebi cele două variante: decide semnul termenului ``a\,r^3``, ca semnul lui ``s`` din Cursul 9.
* **Supercritică:** ciclul limită se naște cu amplitudine ``0``, care crește ca ``\sqrt{\mu}``. Trecerea de la echilibru la oscilații este **treptată și reversibilă**: dacă ``\mu`` scade din nou sub ``0``, oscilațiile se sting.
* **Subcritică:** pentru ``-\frac14 < \mu < 0`` echilibrul este stabil, dar coexistă cu un ciclu mare stabil; ciclul instabil (punctat) este **pragul** dintre cele două bazine de atracție. O perturbație mică se stinge, una mare declanșează oscilații mari. La ``\mu > 0`` sistemul sare **brusc** pe ciclul mare, cu amplitudinea ``r \approx 1``, fără niciun avertisment din partea amplitudinii.
* Revenirea nu este simetrică: odată pornite, oscilațiile mari persistă pînă cînd ``\mu`` coboară sub ``-\frac14``: **histerezis**, ca la comutatorul lac din Cursul 6 (Exercițiul 3).

Pentru un ecolog sau un medic diferența este esențială: lîngă o bifurcație supercritică apar întîi oscilații mici, care avertizează; o bifurcație subcritică produce dintr-odată oscilații mari, iar efectul nu se anulează prin simpla readucere a parametrului la valoarea dinainte.

### ✅ Verificare rapidă
Pentru varianta subcritică cu ``\mu = -0.16``, calculați razele ``r_-`` și ``r_+`` ale celor două cicluri. Desenați linia de fază a ecuației ``r' = r\,(\mu + r^2 - r^4)`` pe ``r \ge 0`` și deduceți stabilitatea lui ``0``, ``r_-`` și ``r_+``. Unde ajunge traiectoria care pornește din ``r = 0.3``? Dar cea din ``r = 0.5``?
"""

# ╔═╡ e5be6a7c-6166-4590-b785-50fb468892b8
hint(md"``\sqrt{1 + 4\mu} = \sqrt{0.36} = 0.6``, deci ``r_-^2 = 0.2`` și ``r_+^2 = 0.8``: ``r_- \approx 0.447`` și ``r_+ \approx 0.894``. Semnul lui ``r'`` este semnul lui ``\mu + r^2 - r^4``: în ``r = 0.3`` avem ``-0.16 + 0.09 - 0.008 < 0``, în ``r = 0.7`` avem ``-0.16 + 0.49 - 0.24 > 0``, în ``r = 1`` avem ``-0.16 < 0``. Săgețile arată spre ``0`` pe ``(0, r_-)``, spre ``r_+`` pe ``(r_-, r_+)`` și înapoi spre ``r_+`` pe ``(r_+, \infty)``: ``0`` și ``r_+`` sînt stabile, ``r_-`` instabil. Din ``r = 0.3`` traiectoria ajunge în echilibru, din ``r = 0.5`` pe ciclul mare.")

# ╔═╡ a1b2c3d4-0015-4a00-8000-000000000015
md"""
## 🔄 3. Bifurcații în timp discret
Pentru ``\mathbf{x}_{n+1} = \mathbf{F}(\mathbf{x}_n)`` echilibrul este stabil dacă toate valorile proprii ale lui ``J(\mathbf{x}^*)`` au ``\lvert\lambda\rvert < 1``, deci stabilitatea se schimbă cînd o valoare proprie traversează **cercul unitate**. Pe cerc sînt trei locuri tipice de trecere, care corespund celor trei laturi ale triunghiului de stabilitate din Cursul 8:

| Valoarea proprie | Latura triunghiului | Bifurcația | Ce se întîmplă | Analogul în timp continuu |
| :---: | :--- | :--- | :--- | :--- |
| ``\lambda = 1`` | dreapta: ``\det J = \operatorname{tr} J - 1`` | șa-nod (fold), transcritică, furcă | ca în secțiunea 2.1 | ``\lambda = 0`` |
| ``\lambda = -1`` | stînga: ``\det J = -\operatorname{tr} J - 1`` | **dublarea perioadei** (flip) | echilibrul devine instabil și apare un ciclu de perioadă ``2`` | nu există pentru echilibre |
| ``\lambda = e^{\pm i\theta}`` | sus: ``\det J = 1``, ``\lvert\operatorname{tr} J\rvert < 2`` | **Neimark–Sacker** | echilibrul devine instabil și apare o **curbă închisă invariantă** | Hopf |

Pentru modelul logistic discret (Cursul 4) avem o singură valoare proprie, ``f'(x^*) = 2 - r``: ea trece prin ``1`` la ``r = 1`` (bifurcația transcritică: echilibrul ``1 - 1/r`` traversează ``0``) și prin ``-1`` la ``r = 3`` (dublarea perioadei). Bifurcația Neimark–Sacker cere cel puțin două variabile.

Pe curba invariantă de după o bifurcație Neimark–Sacker, punctele ``\mathbf{x}_n`` nu se mișcă continuu, ca pe un ciclu limită, ci **sar** de-a lungul curbei, rotindu-se cu aproximativ unghiul ``\theta`` la fiecare pas (Cursul 8). Populațiile oscilează cu perioada de aproximativ ``360°/\theta`` generații, dar, în general, nu revin niciodată exact în aceeași stare.

### 3.1. Gazde, parazitoizi și dependența de densitate
În Cursul 9 am văzut că modelul Nicholson–Bailey nu are niciun echilibru stabil de coexistență și am întrebat ce mecanism ar putea stabiliza sistemul (Exercițiul 5). Primul mecanism din listă, **dependența de densitate la gazde**, a fost studiat de J. R. Beddington, C. A. Free și J. H. Lawton (1975). Cu densitățile scalate convenabil:
```math
\begin{aligned}
H_{n+1} &= H_n\,e^{\,r(1 - H_n) - P_n} \\
P_{n+1} &= c\,H_n\left(1 - e^{-P_n}\right) .
\end{aligned}
```
Fără parazitoizi, gazdele cresc după modelul **Ricker** din Cursul 4, cu capacitatea de suport ``1``; ``c`` este numărul de parazitoizi care ies dintr-o gazdă parazitată.

**Echilibrul fără parazitoizi** ``(1, 0)``. Jacobiana este triunghiulară:
```math
J(1, 0) = \begin{pmatrix} 1 - r & -1 \\ 0 & c \end{pmatrix}, \qquad \lambda_1 = 1 - r, \quad \lambda_2 = c .
```
Valoarea proprie ``\lambda_2 = c`` este **criteriul invaziei** în timp discret: cîțiva parazitoizi sosiți într-o populație de gazde la capacitatea de suport se înmulțesc de ``c`` ori pe generație (``1 - e^{-P} \approx P``). Pentru ``c > 1`` ei se instalează: la ``c = 1`` are loc o bifurcație **transcritică** (``\lambda = 1``), iar din ``(1, 0)`` se naște echilibrul de coexistență ``(H^*, P^*)``, cu ``P^* = r\,(1 - H^*)``, pe care îl calculăm numeric.

### 🎛️ Experimentați
Încercați două scenarii:
1. ``r = 1``: creșteți ``c`` de la ``0.5`` la ``5``. Urmăriți punctul ``(\operatorname{tr} J, \det J)``.
2. ``c = 1.2``: creșteți ``r`` de la ``1`` la ``2.6``.

În stînga sînt desenate ``800`` de generații: primele ``500`` cu gri (regimul tranzitoriu), ultimele ``300`` colorate după generație.

Creșterea gazdelor ``r``: $(@bind r_bfl PlutoUI.Slider(0.5:0.05:2.8, show_value=true, default=1.0))
``\quad`` Eficiența parazitoizilor ``c``: $(@bind c_bfl PlutoUI.Slider(0.5:0.1:5.0, show_value=true, default=2.0))
"""

# ╔═╡ a1b2c3d4-0018-4a00-8000-000000000018
let
	r, c = r_bfl, c_bfl
	F(u) = (u[1] * exp(r * (1 - u[1]) - u[2]), c * u[1] * (1 - exp(-u[2])))
	# echilibrul de coexistență: P* > 0 este rădăcina lui c(1 − P/r)(1 − e^{−P}) − P (bisecție)
	if c > 1
		G(P) = c * (1 - P / r) * (1 - exp(-P)) - P
		a, b = 1e-9, r
		for _ in 1:100
			m = (a + b) / 2
			G(m) > 0 ? (a = m) : (b = m)
		end
		e = (1 - a / r, a)
	else
		e = (1.0, 0.0)
	end
	J = jacobiana(F, collect(e))
	λ = eigvals(J)
	ρ = maximum(abs.(λ))
	stabil = ρ < 1
	unghi = abs(imag(λ[1])) > 1e-9 ? @sprintf(",  θ ≈ %.0f°", rad2deg(abs(angle(λ[1])))) : ""

	N, k0 = 800, 500
	U = iteratii(F, (0.8e[1] + 0.2, 0.8e[2] + 0.1), N)
	h, p = first.(U), last.(U)

	fig = Figure(size = (1300, 470))
	ax1 = Axis(fig[1, 1], title = "Planul fazelor (r = $r, c = $c)",
		subtitle = c > 1 ? @sprintf("echilibrul de coexistență (%.3f, %.3f)", e...) :
			"parazitoizii nu se pot instala: echilibrul (1, 0)",
		xlabel = "Gazde (H)", ylabel = "Parazitoizi (P)", aspect = 1, limits = (0, 2.6, 0, 3))
	lines!(ax1, h[1:60], p[1:60], color = (:gray60, 0.6), linewidth = 1)
	scatter!(ax1, h[1:k0], p[1:k0], color = (:gray60, 0.6), markersize = 5)
	scatter!(ax1, h[k0+1:end], p[k0+1:end], color = k0+1:N+1, colormap = :viridis, markersize = 7)
	echilibru!(ax1, e..., stabil)

	ax2 = Axis(fig[1, 2], title = "Triunghiul de stabilitate (Cursul 8)",
		subtitle = "λ = " * join(unique(fmtλ.(λ)), ",  ") * @sprintf(",  |λ|max = %.3f", ρ) * unghi,
		xlabel = "tr J", ylabel = "det J", limits = (-2.7, 2.7, -1.5, 2.0))
	poly!(ax2, Point2f[(-2, 1), (2, 1), (0, -1)], color = (:seagreen, 0.15),
		strokecolor = :seagreen, strokewidth = 2)
	hlines!(ax2, 0, color = :gray70)
	vlines!(ax2, 0, color = :gray70)
	ts = range(-2.7, 2.7, length = 200)
	lines!(ax2, ts, ts .^ 2 ./ 4, color = :gray50, linestyle = :dot, linewidth = 2)
	text!(ax2, 1.3, -0.3, text = "λ = 1", align = (:left, :center), fontsize = 14)
	text!(ax2, -1.3, -0.3, text = "λ = −1", align = (:right, :center), fontsize = 14)
	text!(ax2, 0, 1.05, text = "|λ| = 1 (complex)", align = (:center, :bottom), fontsize = 14)
	scatter!(ax2, [tr(J)], [det(J)], color = :crimson, markersize = 16, strokewidth = 1.5)

	ax3 = Axis(fig[1, 3], title = "Ultimele 60 de generații", xlabel = "Generația (n)",
		ylabel = "Densitate", limits = (N - 60, N, 0, 1.35 * max(maximum(h[end-60:end]), maximum(p[end-60:end]))))
	scatterlines!(ax3, N-60:N, h[end-60:end], color = :seagreen, markersize = 6, label = "gazde H")
	scatterlines!(ax3, N-60:N, p[end-60:end], color = :crimson, markersize = 6, label = "parazitoizi P")
	axislegend(ax3, position = :rt, orientation = :horizontal, backgroundcolor = (:white, 0.85))
	fig
end

# ╔═╡ 897b646f-fab1-4caa-99c6-3b1fdd6d5ed9
md"""
### 🤔 Ce am observat?
* **Scenariul 1** (``r = 1``). Pentru ``c < 1`` parazitoizii dispar. La ``c = 1`` punctul ``(\operatorname{tr} J, \det J)`` este pe latura din dreapta (``\lambda = 1``): bifurcația transcritică. Pentru ``c`` puțin mai mare decît ``1`` coexistența este stabilă: dependența de densitate a gazdelor a stabilizat modelul Nicholson–Bailey. Cînd ``c`` crește, valorile proprii devin complexe, iar ``\lvert\lambda\rvert`` crește; la ``c \approx 3.1`` punctul iese prin latura de sus a triunghiului: **bifurcația Neimark–Sacker**. Generațiile se așază pe o curbă închisă și oscilează cu perioada de aproximativ ``360°/49° \approx 7`` generații. Parazitoizii **prea eficienți** destabilizează sistemul.
* **Scenariul 2** (``c = 1.2``). La ``r \approx 2.3`` punctul iese prin latura din stînga: o valoare proprie trece prin ``-1``, **dublarea perioadei**. Gazdele alternează între ani buni și ani slabi, ca în modelul Ricker din Cursul 4; în simulare, aceste oscilații îi elimină pe parazitoizi (``P_n \to 0``).
* Același model, cu doi parametri, ne-a arătat toate cele trei moduri în care un echilibru discret își poate pierde stabilitatea.

### ✅ Verificare rapidă
Calculați derivatele parțiale ale celor două componente ale modelului în ``(1, 0)`` și regăsiți ``J(1, 0)``. Pentru ce valori ale lui ``r`` și ``c`` este echilibrul ``(1, 0)`` stabil? Interpretați biologic fiecare condiție.
"""

# ╔═╡ 28d9521b-98eb-4c3d-8179-fae3b3b17063
hint(md"Cu ``F_1 = H\,e^{r(1 - H) - P}`` și ``F_2 = c\,H\,(1 - e^{-P})``: ``\partial F_1/\partial H = e^{r(1 - H) - P}\,(1 - rH) = 1 - r``, ``\partial F_1/\partial P = -H\,e^{r(1 - H) - P} = -1``, ``\partial F_2/\partial H = c\,(1 - e^{-P}) = 0``, ``\partial F_2/\partial P = c\,H\,e^{-P} = c``. Valorile proprii sînt ``1 - r`` și ``c``. Condițiile: ``\lvert 1 - r\rvert < 1``, adică ``0 < r < 2`` (fără parazitoizi, gazdele se stabilizează la capacitatea de suport: modelul Ricker din Cursul 4, unde dublarea perioadei are loc la ``r = 2``), și ``c < 1`` (parazitoizii nu pot invada: fiecare generație de parazitoizi rari este mai mică decît precedenta).")

# ╔═╡ a1b2c3d4-0024-4a00-8000-000000000024
md"""
## 📝 4. Recapitulare și exerciții

### 🧠 Recapitulare
- ⚖️ Un sistem este **conservativ** dacă are o **constantă a mișcării** ``H``: ``\frac{\partial H}{\partial x}\,f + \frac{\partial H}{\partial y}\,g = 0``. Traiectoriile sînt curbele de nivel ale lui ``H``.
- 📌 Un echilibru care este **minim sau maxim strict** al lui ``H`` este un **centru**, chiar dacă liniarizarea nu decide. Așa am demonstrat că ``(1, 1)`` este un centru pentru rîși și iepuri. Un **punct șa al suprafeței** ``z = H`` este un punct șa al sistemului, iar curbele de nivel care trec prin el sînt **separatoare** (orbite homoclinice sau heteroclinice).
- 🚫 Sistemele conservative **nu au atractori**: oscilațiile lor depind de starea inițială și dispar la o perturbare oricît de mică a ecuațiilor. Dacă ``H`` **scade** de-a lungul traiectoriilor, ea este o **funcție Liapunov** și garantează stabilitatea.
- 🦋 Echilibrele sistemelor continue își pierd stabilitatea, tipic, prin ``\lambda = 0`` (șa-nod, transcritică, furcă) sau prin ``\lambda = \pm i\beta`` (Hopf). Variantele **supercritice** sînt treptate și reversibile; cele **subcritice** produc salturi bruște și histerezis.
- 🔄 Echilibrele sistemelor discrete își pierd stabilitatea prin ``\lambda = 1``, ``\lambda = -1`` (dublarea perioadei) sau ``\lambda = e^{\pm i\theta}`` (Neimark–Sacker): cele trei laturi ale triunghiului de stabilitate.

| Bifurcația | Timp continuu | Timp discret | Ce se întîmplă |
| :--- | :---: | :---: | :--- |
| **Șa-nod (fold)** | ``\lambda = 0`` | ``\lambda = 1`` | apare sau dispare o pereche de echilibre (unul stabil, unul instabil) |
| **Transcritică** | ``\lambda = 0`` | ``\lambda = 1`` | două echilibre se ciocnesc și își schimbă stabilitatea |
| **Furcă** | ``\lambda = 0`` | ``\lambda = 1`` | într-un sistem simetric, un echilibru se desface în trei |
| **Hopf / Neimark–Sacker** | ``\lambda = \pm i\beta`` | ``\lambda = e^{\pm i\theta}`` | echilibrul devine instabil; apare un ciclu limită, respectiv o curbă închisă invariantă |
| **Dublarea perioadei (flip)** | — | ``\lambda = -1`` | punctul fix devine instabil; apare un ciclu de perioadă ``2`` |

- 🔭 Cu acest curs încheiem partea despre sisteme dinamice deterministe. În Cursul 11 trecem la **statistică și probabilități**: cum descriem variabilitatea și hazardul din datele biologice.

---
### ✍️ Exerciții
**Exercițiul 1 (modelul Lotka–Volterra general).** Fie ``I' = a\,I - b\,I\,R``, ``R' = c\,I\,R - d\,R``, cu ``a, b, c, d > 0``.

a) Găsiți echilibrul de coexistență ``(I^*, R^*)``.

b) Arătați că ``H(I, R) = c\,I - d\ln I + b\,R - a\ln R`` este o constantă a mișcării.

c) Arătați că ``(I^*, R^*)`` este un minim strict al lui ``H``, deci un centru.

d) *(opțional)* **Principiul lui Volterra.** Fie ``T`` perioada unei orbite. Integrînd ``(\ln I)' = a - b\,R`` de la ``0`` la ``T``, arătați că media rîșilor pe o perioadă, ``\frac1T\int_0^T R(t)\,dt``, este egală cu ``R^*``. Ce se întîmplă cu media iepurilor și cu media rîșilor dacă ambele specii sînt vînate (``a`` scade, ``d`` crește)?
"""

# ╔═╡ bca2e4b6-4cea-470e-9bfa-44b5eae2f79a
hint(md"a) ``I' = I\,(a - bR) = 0`` și ``R' = R\,(cI - d) = 0`` cu ``I, R > 0`` dau ``(I^*, R^*) = \left(\dfrac{d}{c},\ \dfrac{a}{b}\right)``. b) ``\dfrac{dH}{dt} = \left(c - \dfrac{d}{I}\right) I\,(a - bR) + \left(b - \dfrac{a}{R}\right) R\,(cI - d) = (cI - d)(a - bR) + (bR - a)(cI - d) = 0``. c) ``H`` este suma funcțiilor ``cI - d\ln I`` și ``bR - a\ln R``; prima are derivata ``c - d/I``, nulă doar în ``I^* = d/c``, și derivata a doua ``d/I^2 > 0``, deci un singur minim; la fel a doua, în ``R^* = a/b``. d) ``\ln I(T) - \ln I(0) = 0 = aT - b\int_0^T R\,dt``, deci media lui ``R`` este ``a/b = R^*``; analog, din ``(\ln R)' = cI - d``, media lui ``I`` este ``d/c = I^*``. Vînătoarea mărește ``d`` și micșorează ``a``: media **iepurilor crește**, iar media **rîșilor scade**. Așa a explicat V. Volterra (1926) observația lui U. D'Ancona: în timpul Primului Război Mondial, cînd pescuitul în Marea Adriatică s-a redus, proporția peștilor răpitori din capturi a crescut.")

# ╔═╡ b9ae8658-ed3a-4e23-9687-7ef9b9e7651d
md"""
**Exercițiul 2 (o funcție Liapunov pentru rîși și iepuri).** În Exercițiul 1 din Cursul 9, iepurii cresc logistic:
```math
I' = I\left(1 - \frac{I}{2}\right) - I\,R, \qquad R' = R\,(I - 1),
```
cu echilibrul de coexistență ``(1, 1/2)``. Fie ``V(I, R) = I - \ln I + R - \frac12\ln R``.

a) Arătați că ``V`` are un minim strict în ``(1, 1/2)``.

b) Arătați că ``\dfrac{dV}{dt} = -\dfrac{(I - 1)^2}{2} \le 0``.

c) Ce puteți spune despre orbitele sistemului? Comparați cu concluzia obținută prin liniarizare în Cursul 9.
"""

# ╔═╡ 48e51a84-10cb-4736-bfbe-562f7b8bea5b
hint(md"a) Ca în Exercițiul 1: ``I - \ln I`` are minimul în ``I = 1``, iar ``R - \frac12\ln R`` are derivata ``1 - \frac{1}{2R}``, nulă în ``R = \frac12``, și derivata a doua ``\frac{1}{2R^2} > 0``. b) ``\left(1 - \frac1I\right)I' = (I - 1)\left(1 - \frac I2 - R\right)`` și ``\left(1 - \frac{1}{2R}\right)R' = \left(R - \frac12\right)(I - 1)``. Adunînd: ``(I - 1)\left(1 - \frac I2 - R + R - \frac12\right) = (I - 1)\cdot\frac{1 - I}{2} = -\frac{(I - 1)^2}{2}``. c) ``V`` scade de-a lungul oricărei traiectorii (strict, în afara dreptei ``I = 1``, pe care traiectoriile nu rămîn decît în echilibru): orbitele coboară în valea lui ``V`` și se apropie de ``(1, 1/2)``. Oscilațiile se sting, iar concluzia este valabilă pentru **orice** stare inițială pozitivă, nu doar lîngă echilibru: liniarizarea din Cursul 9 (spirală stabilă) spunea doar ce se întîmplă local. Centrul modelului Lotka–Volterra este, ca de obicei, distrus de o mică modificare a ecuațiilor.")

# ╔═╡ 4b446403-bd0c-4268-b9b5-f76eb01c7907
md"""
**Exercițiul 3 (histerezis la bifurcația Hopf subcritică).** Codul de mai jos crește încet parametrul ``\mu`` de la ``-0.4`` la ``0.4`` și apoi îl scade înapoi, în pași de ``0.05``. La fiecare pas sistemul din secțiunea 2.2 este simulat pornind din starea finală a pasului anterior, la care adăugăm o mică perturbație (``0.01``), iar la sfîrșit măsurăm amplitudinea oscilațiilor.

a) La ce valoare a lui ``\mu`` pornesc oscilațiile, cînd ``\mu`` crește? Ce amplitudine au?

b) La ce valoare se opresc, cînd ``\mu`` scade?

c) Explicați rezultatul cu diagrama de bifurcație. Repetați pentru varianta supercritică (``tip = :super``).
"""

# ╔═╡ 3f46efd0-3b9a-44a3-9371-0966facc6f52
# EXERCIȚIUL 3: schimbați tip = :sub în tip = :super și rulați din nou
let
	tip = :sub
	g(ρ) = tip == :super ? -ρ : ρ - ρ^2
	μs = -0.4:0.05:0.4

	# parcurge valorile din μ_lista, pornind din starea u; întoarce amplitudinile și starea finală
	function baleiaj(μ_lista, u)
		A = Float64[]
		for μ in μ_lista
			F(v) = (μ * v[1] - v[2] + v[1] * g(v[1]^2 + v[2]^2),
				v[1] + μ * v[2] + v[2] * g(v[1]^2 + v[2]^2))
			t, (X, Y) = solutie(F, (u[1] + 0.01, u[2]), 150; h = 0.02)
			push!(A, maximum(hypot.(X, Y)[t .>= 120]))
			u = (X[end], Y[end])
		end
		A, u
	end
	A_sus, u = baleiaj(μs, (0.0, 0.0))
	A_jos, _ = baleiaj(reverse(μs), u)

	fig = Figure(size = (800, 480))
	ax = Axis(fig[1, 1], title = "Hopf " * (tip == :super ? "supercritică" : "subcritică") *
		": μ crește, apoi scade", xlabel = "μ", ylabel = "Amplitudinea oscilațiilor r",
		limits = (-0.42, 0.42, -0.05, 1.3))
	scatterlines!(ax, μs, A_sus, color = :crimson, markersize = 12, linewidth = 2,
		label = "μ crește →")
	scatterlines!(ax, reverse(μs), A_jos, color = :royalblue, marker = :utriangle,
		markersize = 12, linewidth = 2, linestyle = :dash, label = "μ scade ←")
	axislegend(ax, position = :lt)
	fig
end

# ╔═╡ 7a25787a-69e0-4dbe-a340-69d73e018d21
hint(md"a) Cînd ``\mu`` crește, amplitudinea rămîne ``0`` pînă la primul pas cu ``\mu > 0`` (``\mu = 0.05``), unde sare brusc la ``r \approx 1.02``. Pentru ``-\frac14 < \mu < 0`` perturbația mică (``0.01 < r_-``) nu ajunge peste ciclul instabil și se stinge. b) Cînd ``\mu`` scade, oscilațiile mari continuă și pentru ``\mu < 0``, cu amplitudinea ``r_+ = \sqrt{(1 + \sqrt{1 + 4\mu})/2}``, care scade doar pînă la ``\approx 0.71``; ele se opresc abia sub ``\mu = -\frac14``, unde ciclul mare dispare (bifurcația șa-nod a ciclurilor). c) Pe intervalul ``\left(-\frac14, 0\right)`` sistemul este bistabil, iar starea lui depinde de istoria parametrului: **histerezis**. În varianta supercritică cele două curbe coincid: amplitudinea ``\sqrt{\mu}`` crește și scade treptat, fără salturi.")

# ╔═╡ 1104361f-2d34-44e2-a20d-c226b7693719
md"""
**Exercițiul 4 (modelul logistic cu întîrziere).** J. Maynard Smith (1968) a propus un model în care competiția pentru resurse acționează cu o generație întîrziere (de exemplu, larvele de anul trecut au consumat hrana):
```math
x_{n+1} = r\,x_n\,(1 - x_{n-1}) .
```
Cu ``y_n = x_{n-1}`` obținem sistemul ``x_{n+1} = r\,x_n(1 - y_n)``, ``y_{n+1} = x_n``.

a) Găsiți echilibrele.

b) Arătați că în echilibrul nenul ``J = \begin{pmatrix} 1 & -(r - 1) \\ 1 & 0 \end{pmatrix}``, deci ``\operatorname{tr} J = 1`` și ``\det J = r - 1``.

c) Folosind triunghiul de stabilitate, arătați că echilibrul nenul este stabil pentru ``1 < r < 2``. Prin ce latură iese punctul ``(\operatorname{tr} J, \det J)`` la ``r = 2``? Ce bifurcație are loc și ce perioadă aproximativă au oscilațiile care apar?

d) Rulați codul pentru ``r = 1.9``, ``2.05`` și ``2.15``.
"""

# ╔═╡ 47abf3bd-c9d8-4d2c-9bc1-646f9e06b770
# EXERCIȚIUL 4: modificați r și rulați
let
	r = 2.05
	F(u) = (r * u[1] * (1 - u[2]), u[1])
	U = iteratii(F, (0.6, 0.5), 1500)
	x, y = first.(U), last.(U)
	xs = 1 - 1 / r
	λ = eigvals(jacobiana(F, [xs, xs]))

	fig = Figure(size = (1100, 450))
	ax1 = Axis(fig[1, 1], title = "Modelul logistic cu întîrziere, r = $r",
		subtitle = "λ = " * join(unique(fmtλ.(λ)), ",  ") * @sprintf(",  |λ| = %.3f", abs(λ[1])),
		xlabel = "xₙ", ylabel = "yₙ = xₙ₋₁", aspect = 1, limits = (0, 1, 0, 1))
	scatter!(ax1, x[1001:end], y[1001:end], color = :purple, markersize = 4)
	echilibru!(ax1, xs, xs, abs(λ[1]) < 1)
	ax2 = Axis(fig[1, 2], title = "Ultimele 60 de generații", xlabel = "Generația (n)",
		ylabel = "xₙ", limits = (1440, 1500, 0, 1))
	scatterlines!(ax2, 1440:1500, x[end-60:end], color = :purple, markersize = 6)
	fig
end

# ╔═╡ eb6e287b-d54d-42ac-a900-cbe2cdee3849
hint(md"a) ``y^* = x^*`` și ``x^* = r\,x^*(1 - x^*)``: ``x^* = 0`` sau ``x^* = 1 - \frac1r``. b) ``\partial x_{n+1}/\partial x = r\,(1 - y^*) = r \cdot \frac1r = 1``, ``\partial x_{n+1}/\partial y = -r\,x^* = -(r - 1)``, iar a doua linie este ``(1,\ 0)``. c) Condițiile lui Jury: ``\lvert r - 1\rvert < 1`` și ``1 < 1 + (r - 1) = r``, adică ``1 < r < 2``. Punctul ``(1,\ r - 1)`` urcă pe verticala ``\operatorname{tr} J = 1`` și iese prin **latura de sus** (``\det J = 1``) la ``r = 2``: bifurcația **Neimark–Sacker**. Acolo ``\lambda = e^{\pm i\theta}`` cu ``2\cos\theta = \operatorname{tr} J = 1``, deci ``\theta = 60°`` și perioada este de aproximativ ``360°/60° = 6`` generații. d) Pentru ``r = 1.9`` iterațiile ajung în echilibru (spiralînd); pentru ``r = 2.05`` și ``2.15`` ele se așază pe o curbă închisă, care crește cu ``r``, iar seria de timp oscilează cu perioada de aproximativ ``6`` generații.")

# ╔═╡ d6526a1b-5bd8-4a0c-be3f-c2044537b917
md"""
**Exercițiul 5 (întrebări de reflecție).**

a) De ce teorema Hartman–Grobman nu poate garanta existența unui centru, chiar dacă valorile proprii sînt ``\pm i\beta``? Cum ocolim această problemă pentru sistemele conservative?

b) Care este diferența dintre un ciclu limită (după o bifurcație Hopf) și o curbă invariantă (după o bifurcație Neimark–Sacker)?

c) Modelul Lotka–Volterra este conservativ. De ce este util pentru a înțelege oscilațiile prădător–pradă, dar nu este considerat un model realist?
"""

# ╔═╡ d73a3c1c-e760-4518-bbd7-128a749b5f52
hint(md"a) Hartman–Grobman se aplică doar echilibrelor hiperbolice; pentru ``\lambda = \pm i\beta`` termenii neliniari pot transforma centrul liniarizării într-o spirală stabilă sau instabilă (Cursul 9, ``r' = s\,r^3``). Pentru un sistem conservativ, traiectoriile sînt prinse pe curbele de nivel ale lui ``H``, care în jurul unui minim strict sînt închise: nu mai pot spirala. b) Pe un ciclu limită starea se mișcă **continuu** și revine exact în punctul de plecare după o perioadă ``T``. Pe o curbă invariantă punctele **sar** de la o generație la alta, rotindu-se cu aproximativ ``\theta``; dacă ``\theta/360°`` nu este un număr rațional, starea nu revine niciodată exact și acoperă, în timp, întreaga curbă (mișcare **cvasiperiodică**). c) Modelul arată mecanismul oscilațiilor (prădătorii rămîn în urma prăzii) și prezice corect mediile (Principiul lui Volterra), dar nu are atractori: amplitudinea depinde de starea inițială, orice perturbare mută sistemul pe altă orbită, iar o mică modificare a ecuațiilor (limitarea prăzii, saturarea prădătorilor) distruge centrul. Oscilațiile robuste din natură, ca ciclul de aproximativ ``10`` ani al rîșilor și iepurilor, se modelează mai bine prin cicluri limită (modelul Rosenzweig–MacArthur din Cursul 6).")

# ╔═╡ Cell order:
# ╟─a1b2c3d4-0000-4a00-8000-000000000000
# ╟─a1b2c3d4-0000-4a00-8000-000000000001
# ╟─ea11f477-efe7-4c83-b4d7-6f34a9aa5821
# ╟─a1b2c3d4-0001-4a00-8000-000000000001
# ╟─d170bbd0-55ac-44ef-b4b4-325eccafdd71
# ╟─5d383576-4582-45f6-b54d-22ba59fb0131
# ╟─a1b2c3d4-0002-4a00-8000-000000000002
# ╟─a1b2c3d4-0003-4a00-8000-000000000003
# ╟─a1b2c3d4-0004-4a00-8000-000000000004
# ╟─bd585dfd-48d8-4133-9845-456c4540bf4a
# ╟─a1b2c3d4-0006-4a00-8000-000000000006
# ╟─2af21502-5218-48de-9b45-460037d4cd66
# ╟─360d07c7-1eb0-4c02-a936-f9c47c969443
# ╟─a1b2c3d4-0011-4a00-8000-000000000011
# ╟─a1b2c3d4-0013-4a00-8000-000000000013
# ╟─ff07d7b4-df2e-4ddf-9c8e-50a15e84237b
# ╟─90616517-27d9-4dde-b006-909860808044
# ╟─a1b2c3d4-0007-4a00-8000-000000000007
# ╟─a1b2c3d4-0009-4a00-8000-000000000009
# ╟─834eb4dc-9554-4d56-9896-2aed834a873d
# ╟─e5be6a7c-6166-4590-b785-50fb468892b8
# ╟─a1b2c3d4-0015-4a00-8000-000000000015
# ╟─a1b2c3d4-0018-4a00-8000-000000000018
# ╟─897b646f-fab1-4caa-99c6-3b1fdd6d5ed9
# ╟─28d9521b-98eb-4c3d-8179-fae3b3b17063
# ╟─a1b2c3d4-0024-4a00-8000-000000000024
# ╟─bca2e4b6-4cea-470e-9bfa-44b5eae2f79a
# ╟─b9ae8658-ed3a-4e23-9687-7ef9b9e7651d
# ╟─48e51a84-10cb-4736-bfbe-562f7b8bea5b
# ╟─4b446403-bd0c-4268-b9b5-f76eb01c7907
# ╠═3f46efd0-3b9a-44a3-9371-0966facc6f52
# ╟─7a25787a-69e0-4dbe-a340-69d73e018d21
# ╟─1104361f-2d34-44e2-a20d-c226b7693719
# ╠═47abf3bd-c9d8-4d2c-9bc1-646f9e06b770
# ╟─eb6e287b-d54d-42ac-a900-cbe2cdee3849
# ╟─d6526a1b-5bd8-4a0c-be3f-c2044537b917
# ╟─d73a3c1c-e760-4518-bbd7-128a749b5f52
