# main.tex review 02: typos, grammar, typesetting

File: `manuscript/main.tex`, commit 10e4fdc (595 lines). Range checked: lines 110 to 576, including the nomenclature,
captions, tables and equations. Line numbers were confirmed by searching the file. No change was made to main.tex.

Scope: language and typesetting only. Numbers and placeholders (`\textbf{X}`) are left to the other reviewers.
Section 2 gives the form chosen for each repeated term. Rows in section 1 that apply such a form refer to section 2
and are not repeated for every occurrence.

## 1. Corrections by line

| Line | Current text | Recommended | Type |
|---|---|---|---|
| 110 | `\versionfootnote{Draft: \today.}% delete before final submission` | Delete the line before submission | LaTeX |
| 116-117 | `%% Source: ... abstract.txt` and `%% Length: 401 words; the ASME limit is 200.` | Delete both comments. The word count in line 117 is out of date (the abstract now has about 220 words, see section 4) | LaTeX |
| 119 | `Reynolds-averaged Navier-Stokes` | `Reynolds-averaged Navier--Stokes` (en dash between two names) | LaTeX |
| 119 | `is the go-to simulation for designers` | `is the standard simulation used by designers` | rule (informal) |
| 119 | `configuring film-cooling within turbine blades` | `configuring film cooling within turbine blades` (noun, no hyphen) | spelling |
| 119 | `These simulation assume` | `These simulations assume` | grammar |
| 119 | `with a elevated centreline` | `with an elevated centreline` | grammar |
| 119 | `In this study the 7-7-7` | `In this study, the 7-7-7` | grammar |
| 119 | `blowing ration of 1.5` | `blowing ratio of 1.5` | spelling |
| 119 | `$k-\omega\ SST$` | `$k$--$\omega$ SST` (SST in roman, outside math) | LaTeX |
| 119 | `$\gamma-Re_\theta$` | `$\gamma$--$\Reth$` (as in Table 1) | LaTeX |
| 119 | `This simulations are compared` | `These simulations are compared` | grammar |
| 119 | `scale resolving LES and DNS simulations` | `scale-resolving LES and DNS` ("DNS simulation" repeats "simulation") | spelling |
| 119 | `ranging from 5-193 million cells` | `ranging from 5 to 193 million cells` | units |
| 119 | `a fully resolved 193M cell DNS simulation` | `a fully resolved 193M DNS` | naming |
| 122 | `The span averaged effectiveness` | `The span-averaged effectiveness` | spelling |
| 122 | `from the 20M cell LES upwards agreed to within` | `from the 20M LES upwards agrees to within` (tense matches "is" later in the sentence) | grammar / naming |
| 122 | `is $21\,\,\%$ lower` | `is $21\,\%$ lower` | units |
| 122 | `away from the wall compared to the mean flow when compared to RANS` | See section 3 | grammar |
| 122 | `is 0.55-0.67 that of the reference` | `is 0.55--0.67 times that of the reference` | grammar / units |
| 122 | `a shorter eddy length-scale` | `a shorter eddy length scale` | spelling |
| 122 | `Additionally the $Pr_t$` | `Additionally, the $Pr_t$` | grammar |
| 122 | `highly anisotropic so a simple` | `highly anisotropic, so a simple` | grammar |
| 182 | `In the high pressure turbine (HPT) gas temperatures` | `In the high-pressure turbine (HPT), gas temperatures` | grammar |
| 182 | `limit of the blade and film cooling` | `limit of the blade, and film cooling` | grammar |
| 182 | `costs cycle efficiency so designers` | `costs cycle efficiency, so designers` | grammar |
| 182 | `Shaped holes lower ... and widens the coverage so they` | See section 3 | grammar |
| 182 | `high speeds and are expected` | `high speeds, and are expected` | grammar |
| 182 | `Current models under predict coolant spread and over predict centreline` | `Current models under-predict coolant spread and over-predict centreline` | spelling |
| 182 | `effectiveness resulting in a inaccurate` | `effectiveness, resulting in an inaccurate` | grammar |
| 185 | `Schtoder and Thole \cite{schroeder2014} have crated a data base` | `\citea{schroeder2014} created a database` | spelling / LaTeX |
| 185 | `free stream turbulence (FST) which will be used as validation` | `free-stream turbulence (FST), which is used as validation` | spelling / grammar |
| 185 | `near a blowing ration ($\BR$)` | `near a blowing ratio ($\BR$)` | spelling |
| 185 | `on a zero pressure gradient flat plate` | `on a zero-pressure-gradient flat plate` | spelling |
| 185 | `Large eddy simulations (LES)\cite{oliver2017}, \cite{oliver2019}` | `Large-eddy simulations (LES) \cite{oliver2017,oliver2019}` | LaTeX |
| 185 | `direct numerical simulations (DNS)\cite{bin2024}` | `direct numerical simulations (DNS) \cite{bin2024}` | LaTeX |
| 185 | `on the same set-up which has been adopted` | `on the same set-up, which has been adopted` | grammar |
| 188 | `$k-\omega$ shear-stress transport` | `$k$--$\omega$ shear-stress transport` | LaTeX |
| 188 | `over predicts the centreline` | `over-predicts the centreline` | spelling |
| 188 | `$\sim 25\,\,\%$` | `$\sim25\,\%$` | units |
| 188 | `Firstly, is the Boussinesq relation,` | `The first is the Boussinesq relation,` | grammar |
| 192 | `one sclar eddy viscosity ($\mu_t$) alines the mean stress and deviatoric mean strain` | `one scalar eddy viscosity ($\mu_t$) aligns the mean stress with the deviatoric mean strain` | spelling / grammar |
| 192 | `$S^*_{ij} = =\tfrac12` | `$S^*_{ij}=\tfrac12` | LaTeX |
| 192 | `turbulent kinetic energy, and over bar is a Reynolds average and a tilde` | `turbulent kinetic energy, an overbar is a Reynolds average and a tilde` | grammar |
| 192 | `Secondly, is the gradient diffusion hypothesis` | `The second is the gradient diffusion hypothesis` | grammar |
| 196 | `anisotropic \cite{kaszeta2000} and LES shows that the counter rotating vortex pair` | `anisotropic \cite{kaszeta2000}, and LES shows that the counter-rotating vortex pair` | grammar / spelling |
| 196 | `is over predicted by SST` | `is over-predicted by SST` | spelling |
| 198 | `%maybe some scope to expand ...` | Delete drafting comment | LaTeX |
| 200 | `$\sim 15\,\,\%$ of peak mean convective flux` | `$\sim15\,\%$ of the peak mean convective flux` | units / grammar |
| 200 | `Behind round holes at $\BR\sim0.5-1$ \citea{stratton2019}` | `Behind round holes at $\BR\sim0.5$--1, \citea{stratton2019}` | units / grammar |
| 200 | `CRVP doiminates the near wall interaction` | `the CRVP dominates the near-wall interaction` | spelling / grammar |
| 200 | `between $2D-4D$ downstream of the hole turbulent flux` | `between $2D$ and $4D$ downstream of the hole, turbulent flux` | units / grammar |
| 200 | `all heat-flux models over predicted centreline effectiveness and a lower value ($Pr_t \sim 0.6$ is needed` | `all heat-flux models over-predicted centreline effectiveness and that a lower value ($Pr_t\sim0.6$) is needed` | spelling / LaTeX / grammar |
| 200 | `found an isotropic gradient diffusion over spreads the coolant` | `found that isotropic gradient diffusion over-spreads the coolant` | grammar / spelling |
| 200 | `at $\VR=1$` | `\VR` is used here before its definition in line 203; define at first use | rule |
| 200 | `$\sim2$ times the wall normal behind round holes` | `$\sim2$ times the wall-normal diffusivity behind round holes` | grammar |
| 200 | `using a anisotropic heat flux model` | `using an anisotropic heat-flux model` | grammar |
| 203 | `Together these studies show` | `Together, these studies show` | grammar |
| 203 | `at intermediate $\BR\sim 1.5$ \citea{schroeder2016b}` | `at intermediate $\BR\sim1.5$, \citea{schroeder2016b}` | grammar |
| 203 | `against a reference fully resolved simulation` | `against a fully resolved reference simulation` | grammar |
| 203 | `Kelvin-Helmholtz roll-ups` | `Kelvin--Helmholtz roll-ups` | LaTeX |
| 203 | `hairpin vorticies` | `hairpin vortices` | spelling |
| 203 | `did not find them when ($\VR\sim1$).` | `did not find them when $\VR\sim1$.` | LaTeX |
| 203 | `has $\VR\sim 1$ for which mixing` | `has $\VR\sim1$, for which mixing` | grammar |
| 205 | `%maybe scope to add a little more justification ...` | Delete drafting comment | LaTeX |
| 207 | `On the suction surface of a cooled HPT the boundary layer` | `On the suction surface of a cooled HPT, the boundary layer` | grammar |
| 207 | `$Re_x>10^6$` (and `$Re_x\sim3 \times 10^5$`) | `$\mathit{Re}_x$`, matching the `\Reth` macro | LaTeX |
| 207 | `set for a HPT blade` | `set for an HPT blade` | grammar |
| 207 | `but the at lower $Re_x$ the size, spacing and position of the perturbation influences` | `but at lower $Re_x$ the size, spacing and position of the perturbation influence` | grammar |
| 207 | `the approach layer is laminar; held laminar in RANS by the $\gamma-Re_\theta$` | `the approach layer is laminar, and it is held laminar in RANS by the $\gamma$--$\Reth$` | grammar / LaTeX |
| 207 | `the model predicted transition` | `the model-predicted transition` | spelling |
| 207 | `in span averaged effectiveness` | `in span-averaged effectiveness` | spelling |
| 207 | `on a flat plate at zero pressure gradient, on on mesh family` | `on a flat plate at zero pressure gradient, on one mesh family` | spelling |
| 212 | `against a fully resolved 193M cell DNS mesh and experiment` | `against the fully resolved 193M DNS and the experiment` | naming / grammar |
| 213 | `of the 50M RANS against the 193M DNS and compare the wall normal and lateral` | `of the RANS 50M against the 193M DNS and compare the wall-normal and lateral` | naming / spelling |
| 214 | `the turbulent heat flux, modelled in the RANS and LES to the reference DNS` | `the turbulent heat flux, modelled in the RANS and LES, to that of the 193M DNS` | grammar / naming |
| 215 | `To test RANS corrections, state what each changes in the film and to test the germinability of the corrections` | `Test RANS corrections, state what each changes in the film and test the generalisability of the corrections` | spelling / grammar |
| 228 | `In this paper a single 7-7-7 hole` | `In this paper, a single 7-7-7 hole` | grammar |
| 228 | `$D = 7.75mm$` | `$D=7.75$\,mm` | units |
| 228 | `$z$ wall normal with the origin lying where the extended centre line of the metering meets` | `$z$ wall-normal, with the origin lying where the extended centreline of the metering section meets` | spelling / grammar |
| 228 | `ove one pitch of $6D$` | `over one pitch of $6D$` | spelling |
| 231 | `\cite{clark2024}.The inlet` | `\cite{clark2024}. The inlet` | LaTeX |
| 231 | `$80,000Pa$` | `$80{,}000$\,Pa` (a bare comma in math mode adds a space) | units |
| 231 | `stagnation temperature ( $T_{0,\infty}$) of $300K$` | `stagnation temperature ($T_{0,\infty}$) of 300\,K` | units / LaTeX |
| 231 | `Additionally at the inlet a Blasius boundary layer` | `Additionally, at the inlet, a Blasius boundary layer` | grammar |
| 231 | `($Re_\theta$) of $\sim140$ is imposed which grows to $Re_\theta \sim 180$` | `($\Reth$) of $\sim140$ is imposed, which grows to $\Reth\sim180$` | LaTeX / grammar |
| 231 | `The inlet freestream Mach number` | `The inlet free-stream Mach number` | spelling |
| 231 | `($Tu$) of $5.5\,\%$` | `($\Tu$) of $5.5\,\%$` | LaTeX |
| 231 | `adiabatic and no-slip with the top boundary being a characteristic free stream boundary condition` | `adiabatic and no-slip, with the top boundary being a characteristic free-stream boundary condition` | grammar / spelling |
| 236 | `is measured though adiabatic wall effectiveness and its pitch average which are,` | `is measured through the adiabatic wall effectiveness and its pitch average, which are,` | spelling / grammar |
| 241 | `Using the 7-7-7 database the operating point was chose to match the peak spanwise effectiveness ($\etab$) at $BR=1.5$ and $DR=1.5$` | `Using the 7-7-7 database, the operating point was chosen to match the peak span-averaged effectiveness at $\BR=1.5$ and $\DR=1.5$` (`\etab` is already defined in line 182) | spelling / LaTeX |
| 244 | `RANS 5M and RANS 50M, 320M LES, 50M ILES (implicit LES and the 100M DNS` | `RANS 5M and RANS 50M, 20M LES, 50M ILES (implicit LES), and the 100M DNS` | naming / LaTeX |
| 244 | `The 193M DNS averaged over 10 through flows (TF) is the reference` | `The 193M DNS, averaged over 10 through-flows (TF), is the reference` | grammar |
| 244 | `coupled density based solver` | `coupled density-based solver` | spelling |
| 244 | `the $k-\omega$ SST model` / `the $\gamma-Re_\theta$ transition model` | `the $k$--$\omega$ SST model` / `the $\gamma$--$\Reth$ transition model` | LaTeX |
| 244 | `Convergence is measured though the fall of residuals by 6-8 decades to a level of $10^{-6}$ on all with the RANS 5M solution ...` | See section 3 | spelling / grammar |
| 244 | `The scale resolving LES and DNS simulations were run with 3DS, a high order compressible finite difference solver` | `The scale-resolving LES and DNS were run with 3DNS, a high-order compressible finite-difference solver` | spelling / naming |
| 244 | `with a seven pint stencil` | `with a seven-point stencil` | spelling |
| 244 | `wall adapting local eddy viscosity (WALE)` | `wall-adapting local eddy-viscosity (WALE)` | spelling |
| 244 | `Comparing the 193M DNS at 6TF and 10TF, ... showing that by 6TF showing convergence` | See section 3 | grammar |
| 244 | `6TF`, `10TF` | `6\,TF`, `10\,TF`, as in Table 1 | units |
| 247 | `stagnation pressure ($p_{0,c}$ and temperature ($T_{0,c}$) of $81110Pa$ and $199K$ applied in every case so` | `stagnation pressure ($p_{0,c}$) and temperature ($T_{0,c}$) of $81{,}110$\,Pa and 199\,K, applied in every case, so` | LaTeX / units / grammar |
| 247 | `in each simulation ranging from 1.498` | `in each simulation, ranging from 1.498` | grammar |
| 247 | `using the method of cite \citea{martin2023} with the domain outlet and top boundary held the free stream static pressure` | `using the method of \citea{martin2023}, with the domain outlet and top boundary held at the free-stream static pressure` | LaTeX / grammar |
| 247 | `In 3DNS these are characteristic boundaries with buffer zones at inlet and outlet to avoid acoustic wave reflections and viscosity follows` | `In 3DNS, these are characteristic boundaries with buffer zones at the inlet and outlet to avoid acoustic wave reflections, and viscosity follows` | grammar |
| 247 | `. in STAR-CCM+ the FST` | `. In STAR-CCM+, the FST` | grammar |
| 250 | `as shown in in \autoref{fig:config}` | `as shown in \autoref{fig:config}` | spelling |
| 250 | `along the the hole axis` | `along the hole axis` | spelling |
| 250 | `the near film and far film all with $z/D\leq4$ and above that limit is the freestream zone` | `the near film and the far film, all with $z/D\leq4$, and above that limit is the free-stream zone` | grammar / spelling |
| 250 | `Due to the 3DNS simulations having a buffer zone beyond $x/D=20$ no data is reported fro these zones in any simulations.` | `As the 3DNS simulations have a buffer zone beyond $x/D=20$, no data are reported for this zone in any simulation.` | spelling / grammar |
| 250 | `$0.05U_\infty/D$` | `$0.05\Uinf/D$` | LaTeX |
| 253-254 | `Equation~\ref{eq:count}`, `Section~\ref{sec:mesh}` (caption) | `\autoref{eq:count}`, `\autoref{sec:mesh}`, as in the text | LaTeX |
| 256 | `{@{}l c c l l c c c c@{}}` | `{@{}l c c l l c c c@{}}` (the table has 8 columns, the specification 9) | LaTeX |
| 272 | `share a 23 block structure and differ in resolution only with coarser meshes` | `share a 23-block structure and differ in resolution only, with coarser meshes` | grammar |
| 272 | `Since a point count of a line must be propagated ... 13 classes which set the dimension for all blocks.` | See section 3 | grammar |
| 272 | `For class with count $N_{193}$ on the 193 mesh using a scalar factor $s$ ... the count of the coarsend mesh, $N$ can be calculated with,` | `For a class with count $N_{193}$ on the 193M mesh, using the scale factor $s$ shown in \autoref{tab:rungs}, the count of the coarsened mesh, $N$, is calculated with,` | spelling / grammar |
| 276 | `so that the number of cells scale as $s^3$` | `so that the number of cells scales as $s^3$` | grammar |
| 276 | `The distribution of N points` | `The distribution of $N$ points` | LaTeX |
| 276 | `are numberd from 0` | `are numbered from 0` | spelling |
| 278 | `m=0,\dots,N-1,` (end of Equation 7, followed by a new sentence) | `m=0,\dots,N-1.` | LaTeX |
| 280 | `Using this method it is guaranteed` | `Using this method, it is guaranteed` | grammar |
| 280 | `The first cell height on the walls were maintained` | `The first cell height on the walls was maintained` | grammar |
| 280 | `different HPC systems` | Define HPC at first use or write "computing systems" | rule |
| 280 | `is a volume weighted mean with per line $s$ ranging from $0.2-0.46$` | `is a volume-weighted mean, with per-line $s$ ranging from 0.2 to 0.46` | spelling / units |
| 283 | `of its grid size ($\Delta_{mesh}$ to the Kolmogorov length scale of the 193M DNS simulation ($\eta_{K,193}$)` | `of its grid size ($\Delta_{\mathrm{mesh}}$) to the Kolmogorov length scale of the 193M DNS ($\eta_{K,193}$)` | LaTeX / naming |
| 288 | `the method of \citea{pope2000} which give $\kappa_{max}\eta_K>1.5$` | `the method of \citea{pope2000}, which gives $\kappa_{\max}\eta_K>1.5$` | grammar / LaTeX |
| 288 | `Using this we can derive that $\Delta/\eta_K\le\pi/1.5\sim2.1$.` | `From this, $\Delta_{\mathrm{mesh}}/\eta_K\le\pi/1.5\sim2.1$ is derived.` | rule / LaTeX |
| 292 | `the fraction of the volume in mesh above a given $\Delta_{mesh}/\eta_{K,193}$` | `the fraction of the mesh volume above a given $\deta$` | grammar / LaTeX |
| 292 | `the film which lines between $2.36\leq x/D\leq20$ and $z/D\leq4$ shown in (b) and within the hole shown in (c) with the bound` | `the film, which lies between $2.36\leq x/D\leq20$ and $z/D\leq4$, in (b) and the hole in (c), with the bound` | spelling / grammar |
| 292 | `Above the plate in the 193M mesh the share above $\Delta_{mesh}/\eta_{K,193} = 2$` | `Above the plate, in the 193M mesh, the share above $\deta=2$` | grammar / LaTeX |
| 292 | `the 5M mesh. in the film it is` | `the 5M mesh. In the film it is` | grammar |
| 292 | `within the hole $26\,\%$ is above the bound with the diffuser being the worst resolved region with $34\,\%$ above caused by ... ( see \autoref{sec:film_effectiveness})` | `$26\,\%$ of the hole volume is above the bound, with the diffuser the worst-resolved region at $34\,\%$, caused by ... (see \autoref{sec:film_effectiveness})` | grammar / LaTeX |
| 292 | `carry most of the dissipation and the results` | `carry most of the dissipation, and the results` | grammar |
| 310 | `This study will use three primary simulations ... and modelling. The RANS 50M on a fine mesh ...` | `This study uses three primary simulations to show the effect of resolution and modelling: the RANS 50M on a fine mesh ..., the 20M LES ... and the reference 193M DNS, against which both are judged.` (second sentence is a fragment) | grammar |
| 327 | `the exact strength and locations of the vorticies differ` | `the exact strength and locations of the vortices differ` | spelling |
| 327 | `visualises the vorticies at a $Q(D/U_\infty)^2=0.005$` | `visualises the vortices with the isosurface $Q(D/\Uinf)^2=0.005$` | spelling / LaTeX |
| 327 | `the horese shoe vorticies (HV)` | `the horseshoe vortex (HV)` (singular, as "the HV wraps" follows) | spelling |
| 327 | `cross-sectional view of streamwise circulation ($\omega_x$)` | `cross-sectional view of streamwise vorticity ($\omega_x$)`, as in the nomenclature | spelling (term) |
| 327 | `at every station while the HV legs` | `at every station, while the HV legs` | grammar |
| 327 | `The images at the right of \autoref{fig:overview} shows the surface $\eta$ showing the match` | `The images at the right of \autoref{fig:overview} show the surface $\eta$ and the match` | grammar |
| 336 | `At the same coolant inlet stagnation pressure the 50M RANS is able to pass` | `At the same coolant inlet stagnation pressure, the RANS 50M passes` | grammar / naming |
| 336 | `The lobes in the scale resolving simulations have twice the cross sectional area ...` | See section 3 | grammar |
| 336 | `a Strouhal number ($St$) of 0.27 which causes the $\BR$ to oscillate too with a lag` | `a Strouhal number ($\St$) of 0.27, which causes $\BR$ to oscillate as well, with a lag` | LaTeX / grammar |
| 339 | `The $\BR$ sets the adiabatic wall effectiveness and in the DNS and LES $\etab$ agree with the low FST experimental values over $x/D$ of 2-4` | `The $\BR$ sets the adiabatic wall effectiveness, and in the DNS and LES $\etab$ agrees with the low-FST experimental values over $x/D$ of 2--4` | grammar / units |
| 339 | `are conducted at $\BR=1.5$, $\DR=1.5$ and two FST levels low ($Tu\sim0.5\,\%$) and high ($Tu\sim13.2\,\%$)` | `were measured at $\BR=1.5$, $\DR=1.5$ and two FST levels: low ($\Tu\sim0.5\,\%$) and high ($\Tu\sim13.2\,\%$)` | grammar / LaTeX |
| 339 | `Unlike the scale resolved simulations the RANS which is on average ...` | See section 3 | grammar |
| 339 | `Panel (b) in the same figure shows the RANS $\eta$ along the centreline` | `Panel (b) of the same figure shows that the RANS $\eta$ along the centreline` | grammar |
| 339 | `mid pitch ($y/D=\pm3$)` | `mid-pitch ($y/D=\pm3$)` | spelling |
| 339 | `below the experiment and DNS/LES showing that` | `below the experiment, the DNS and the LES, showing that` | naming / grammar |
| 339 | `$|y/D|\leq \pm1.5$` | `$|y/D|\leq1.5$` | LaTeX |
| 342 | `At $y/D=\pm1.5$ and $x/D=4$ the DNS and LES` | `At $y/D=\pm1.5$ and $x/D=4$, the DNS and LES` | grammar |
| 342 | `thorughout the domain` | `throughout the domain` | spelling |
| 342 | `At mid pitch they lie below` | `At mid-pitch they lie below` | spelling |
| 342 | `but the latter $x/D=10$ and $20$ stations it lies below as the film gets wider` | `but at the later $x/D=10$ and 20 stations it lies below, as the film gets wider` | grammar |
| 342 | `These difference at in the exact shape explains the match` | `These differences in the exact shape explain the match` | spelling / grammar |
| 342 | `of the scale resolved simulations where the depressed centreline and mid pitch $\eta$ compensates for` | `of the scale-resolved simulations, where the depressed centreline and mid-pitch $\eta$ compensate for` | grammar / spelling |
| 342 | `The pitch wise differences` | `The pitchwise differences` | spelling |
| 345 | `upstream of the holes so at the holes the approach boundary layer is already turbulent while in the simulations` | `upstream of the holes, so at the holes the approach boundary layer is already turbulent, while in the simulations` | grammar |
| 345 | `compared to the simulations so the experiments` | `compared to the simulations, so the experiments` | grammar |
| 345 | `shows the DNS/LES $\eta$ rising` | `shows the DNS and LES $\eta$ rising` | naming |
| 345 | `transitioning from laminar to turbulent indicated by the mid pitch intermittency ($\gamma_{mid}$)` | `transitioning from laminar to turbulent, indicated by the mid-pitch intermittency ($\gamma_{\mathrm{mid}}$)` | grammar / LaTeX |
| 348 | `in the scale resolved simulations, is governed by the instantaneous motion of turbulent eddies which in RANS` | `in the scale-resolved simulations, is governed by the instantaneous motion of turbulent eddies, which in RANS` | spelling / grammar |
| 348 | `To compare the RANS and scale resolved DNS/LES and effective eddy viscosity ($\mu_{eff}$) is defined following \cite{wu2018} that calculates ...` | See section 3 | grammar / LaTeX |
| 352 | `Its spanwise mean is following the method described in ... with in valid points greyed out` | `Its span mean is taken following the method described in \autoref{sec:config} and is shown in \autoref{fig:meff}, with invalid points greyed out` | grammar / spelling |
| 352 | `at which the 50M RANS and the 193M DNS eddy viscosities equal each other rising from` | `at which the RANS 50M and the 193M DNS eddy viscosities are equal, rising from` | naming / grammar |
| 352 | `this line $z_x$ as above this line there generally a good match` | `this line $z_x$, as above this line there is generally a good match` | grammar |
| 352 | `the $\mu_{eff}$ of the 20M LES is close to ... at most locations but $z_x$ is re plotted for reference` | `the $\meff$ of the 20M LES is close to ... at most locations; $z_x$ is replotted for reference` | spelling / LaTeX |
| 365 | `Table~\ref{tab:fluxterms}) (b) $J_w^{\mathrm{m}}$` | `\autoref{tab:fluxterms}): (b) $J_w^{\mathrm{m}}$` (colon missing before the panel list) | LaTeX |
| 371 | `The DNS/LES CRVP strength ($\Gamma/(U_\infty D)$) agree with each other and both are weaker than the RANS which agrees with` | See section 3 | grammar / naming |
| 371 | `for SST type models` | `for SST-type models` | spelling |
| 371 | `Comparing the vortex strengths initially the RANS is` | `Comparing the vortex strengths, initially the RANS is` | grammar |
| 371 | `with the differnce reducing` | `with the difference reducing` | spelling |
| 371 | `By $x/D\geq15$ the CRVP strengths` | `For $x/D\geq15$, the CRVP strengths` | grammar |
| 371 | `but the fractional difference remain high` | `but the fractional difference remains high` | grammar |
| 371 | `$x/D$ 4-20 whereas in RANS they are undetectable past $x/D\sim4.1$\\` | `$x/D$ of 4--20, whereas in the RANS they are undetectable past $x/D\sim4.1$.\\` (full stop missing) | units / grammar |
| 374, 378 | `Equations~\ref{eq:Jw}` (caption) and `Eq.~\ref{eq:Jw}` (header) | One form in the table; `\autoref` as in the text | LaTeX |
| 384-385 | `swap \textbf{\#}`, `swap \raisebox{-0.5ex}{\textbf{*}}` | Match the text notation `$J^{s}_{w,\#}$`, `$J^{s}_{w,*}$`, e.g. `swap ($\#$)` and `swap ($*$)` in math, without `\textbf` or `\raisebox` | LaTeX |
| 391 | `The overall vortex location and strength, particularly of the CRVP, controls the transport` | `The overall vortex location and strength, particularly of the CRVP, control the transport` | grammar |
| 391 | `in the near wall control volume with the top defined by horizontal plane following $z_x$ and sides by vertical planes at $y/D=\pm0.5$ shown in ... by the dashed lines` | `in the near-wall control volume, with the top defined by a surface following $z_x$ and the sides by vertical planes at $y/D=\pm0.5$, shown by the dashed lines in ...` | grammar |
| 392 | `The coolant is identified, by the scalar ... with $\Delta h_0=h_{0,\infty} h_{0,c}$, of the Favre-mean ...` | See section 3 (minus sign missing: `h_{0,\infty}-h_{0,c}`) | LaTeX / grammar |
| 392 | `Within the section $z/D\leq2$ and $x/D$ 4-20 in both the 193M DNS and 50M RANS the coolant flow rate stays constant at $\sim5.7gs^{-1}$` | `Within the region $z/D\leq2$ and $x/D$ of 4--20, in both the 193M DNS and the RANS 50M, the coolant flow rate stays constant at $\sim5.7$\,g\,s$^{-1}$` | units / naming / grammar |
| 395 | `Wall normal mass flux per unit length ... and horizontal mass flux per unit length` | `The wall-normal flux per unit length ... and the horizontal flux per unit length` | spelling / grammar |
| 397-398 | `\label{eq:Jw}\\` and `\label{eq:Jy}` (no punctuation; text continues with "where") | `,` at the end of both lines | LaTeX |
| 400 | `the superscript $a$ is the kind of flux mean ($m$) or turbulent ($t$)` | `the superscript $a$ is the kind of flux, mean (m), turbulent (t) or swap (s)`; roman letters as in Table 2 | grammar / LaTeX |
| 400 | `The 50M RANS uses $Pr_t=0.9$` | `The RANS 50M uses $Pr_t=0.9$` | naming |
| 400 | `The swap rows of \autoref{tab:fluxterms} takes the mass flux ... and vice-versa and compares them` | `The swap rows of \autoref{tab:fluxterms} take the mass flux ... and vice versa, and compare them` | grammar / spelling |
| 403 | `shows the budget of $J_w$ where dashed lines` | `shows the budget of $J_w$, where dashed lines` | grammar |
| 403 | `In the DNS and LES turbulence carries more turbulence vertically out of the control volume whereas` | `In the DNS and LES, turbulence carries more coolant vertically out of the control volume, whereas` | grammar |
| 403 | `from $x/D=4$ and the same is never true` | `from $x/D=4$, and the same is never true` | grammar |
| 403 | `At $x/D=4,10$ and 20 $J_{w,RANS}^t$ is \textbf{X,0.45} and \textbf{X} lower` | `At $x/D=4$, 10 and 20, $J_{w,\mathrm{RANS}}^{\mathrm{t}}$ is \textbf{X}, 0.45 and \textbf{X} times that of the DNS` | grammar / LaTeX |
| 403 | `a faster upwards velocity` | `a faster upward velocity` (adjective) | grammar |
| 403 | `Comparing the results at it is observed that` | `Comparing the two swap fluxes, it is observed that` (stray "at") | grammar |
| 403 | `shwoing that near the hole` | `showing that near the hole` | spelling |
| 403 | `For $x/D\geq10$ $J_{w,*}^s \sim J_{w,\#}^s$` | `For $x/D\geq10$, $J_{w,*}^{\mathrm{s}}\sim J_{w,\#}^{\mathrm{s}}$` | grammar / LaTeX |
| 403 | `the stronger up-wash and concentrated coolant have an equal contribution` | `the stronger upwash and the concentrated coolant contribute equally` | spelling / grammar |
| 406 | `Across the pitch RANS has a stronger inward mean sweep ... compared to DNS` | `Across the pitch, the RANS has a stronger inward mean sweep ... compared to the DNS` | grammar |
| 406 | `at $x/D=10$ its is still $1.56$ times` | `at $x/D=10$ it is still 1.56 times` | spelling |
| 406 | `$J_{y,RANS}^t$ starts initially \textbf{X} times lower than  $J_{y,DNS}^t$ by $x/D=10$ ...` | See section 3 | grammar |
| 406 | `at all locations with a slight deficit` | `at all locations, with a slight deficit` | grammar |
| 406 | `Due to the choice of control volume there is` | `Due to the choice of control volume, there is` | grammar |
| 406 | `The outward transport mainly turbulent, occurs` | `The outward transport, mainly turbulent, occurs` | grammar |
| 406 | `being $2gs^{-1}$ outward` | `being 2\,g\,s$^{-1}$ outward` | units |
| 409 | `In the RANS t $x/D=10$ the centreline up wash` | `In the RANS at $x/D=10$, the centreline upwash` | spelling |
| 409 | `consistent with the narrow film width and by $x/D=20$ the RANS width is $0.75$ that of the DNS` | `consistent with the narrow film, and by $x/D=20$ the RANS width is 0.75 times that of the DNS` | grammar |
| 412 | `in both RANS and DNS simulations but is able to do so` | `in both the RANS and the DNS, but at a higher rate in the 193M DNS` (delete "is able to do so") | grammar |
| 412 | `This is seen in \autoref{fig:latdiff} where ratio of lateral to wall normal diffusivity` | `This is seen in \autoref{fig:latdiff}, where the ratio of lateral to wall-normal diffusivity` | grammar / spelling |
| 412 | `A scalar $Pr_t$, as used in RANS gives` | `A scalar $Pr_t$, as used in RANS, gives` | grammar |
| 412 | `At the edges of the film $y/D\geq \pm 1.5$ the ratio of $\alpha_y/\alpha_z$` | `At the edges of the film ($|y/D|\geq1.5$), the ratio $\alpha_y/\alpha_z$` | LaTeX / grammar |
| 412 | `by $x/D=19$ while the LES gives` | `by $x/D=19$, while the LES gives` | grammar |
| 412 | `This is an effect of resolution, at the film edges` | `This is an effect of resolution: at the film edges` | grammar |
| 412 | `match DNS within about $10\,\%$` | `match the DNS to within about $10\,\%$` | grammar |
| 412 | `and therefore LES carries more heat` | `and therefore the LES carries more heat` | grammar |
| 412 | `over the entire film $\alpha_y/\alpha_z$ is $\sim1$ so the anisotropy is concentrated within the edge of the film meaning that ... the wall normal and lateral` | `over the entire film, $\alpha_y/\alpha_z$ is $\sim1$, so the anisotropy is concentrated at the edge of the film, meaning that ... the wall-normal and lateral` | grammar / spelling |
| 412 | `\\` at the end of the paragraph, followed by a figure and `\subsection` | Delete `\\` (no `\noindent` paragraph follows) | LaTeX |
| 421 | `\label{eddy_viscosity}` | `\label{sec:eddy_viscosity}` | LaTeX |
| 422 | `The effictive eddy viscosity, as derived in` | `The effective eddy viscosity, as defined in` | spelling |
| 426 | `the angle between $-a$ and $S*$` | `the angle between $-a$ and $S^*$` | LaTeX |
| 426 | `The difference between the 50M RANS and 20M LES compared to the 193M DNS` | `The difference of the RANS 50M and the 20M LES from the 193M DNS` | naming / grammar |
| 427-429 | `\begin{multline}` around a single line, no end punctuation | `\begin{equation}` ... `,` (multline needs two or more lines) | LaTeX |
| 430 | `and can can exactly be compared as differences in density,energy, length scale` | `and can be compared exactly as differences in density, energy, length scale` | spelling / LaTeX |
| 430 | `are read together as $\Leff$ uses` | `are read together, as $\Leff$ uses` | grammar |
| 430 | `stress that dos not contribute towards eddy viscosity which the alignment term compensates for` | `stress that does not contribute to the eddy viscosity, which the alignment term compensates for` | spelling / grammar |
| 430 | `RANS has $cos \theta =1$ by construction and by definition ... than that of the DNS simulation` | `The RANS has $\cos\theta=1$ by construction, and by definition ... than that of the DNS` | LaTeX / grammar |
| 430 | `The volume averaged total eddy viscosity deficit spit into its components above and below $z_x$ is shown` | `The volume-averaged total eddy-viscosity deficit, split into its components above and below $z_x$, is shown` | spelling / grammar |
| 433 | `The RANS eddy viscosity id $\sim0.6$ times` | `The RANS eddy viscosity is $\sim0.6$ times` | spelling |
| 433 | `within $10\,\%$ for the DNS` | `within $10\,\%$ of the DNS` | grammar |
| 433 | `$L_{eff}$ in the RANS` | `$\Leff$ in the RANS` | LaTeX |
| 433 | `while the $K^{1/2}$ term is $X$ times smaller` | `while the $k^{1/2}$ term is \textbf{X} times smaller` (lower-case $k$; placeholder in the same form as elsewhere) | LaTeX |
| 433 | `The alignment terms acts to recover` | `The alignment term acts to recover` | grammar |
| 433 | `$(cos \theta)_{\mathit{RANS}}/(cos \theta)_{\mathit{DNS}}$, where $(cos \theta)_{\mathit{RANS}} = 1$` | `$(\cos\theta)_{\mathrm{RANS}}/(\cos\theta)_{\mathrm{DNS}}$, where $(\cos\theta)_{\mathrm{RANS}}=1$` | LaTeX |
| 433 | `by coincidence not by design` | `by coincidence, not by design` | grammar |
| 433 | `Above $z_x$ the RANS and DNS agreement` | `Above $z_x$, the agreement between the RANS and the DNS` | grammar |
| 433 | `on average though the entire region but its individual factors` | `on average throughout the region, but its individual factors` | spelling / grammar |
| 433 | `so the Boussinesq assumption holds stronger` | `so the Boussinesq assumption holds better` | grammar |
| 433 | `a length $0.80$ of that of the DNS` | `a length 0.80 times that of the DNS` | grammar |
| 433 | Paragraph ends without `\\`; line 442 starts with `\noindent` | Add `\\` at the end of line 433, as in the other paragraphs | LaTeX |
| 438 | `$\ln(\mu/\meff^{193})$` (caption) | `$\ln(\meff/\meff^{193})$`, as in Equation 13 | LaTeX |
| 443 | `is caused by the wall that eddy viscosity models used in RANS cannot represent` | See section 3 | grammar |
| 443 | `lies in the wall normal components, with the wall strongly dampening wall normal fluctuations` | `lies in the wall-normal components, with the wall strongly damping wall-normal fluctuations` | spelling |
| 443 | `Over $x/D$ 4-20 the aligned fraction` | `Over $x/D$ of 4--20, the aligned fraction` | units / grammar |
| 443 | `unable to model this anisotropy so fails in this region` | `unable to model this anisotropy and so fails in this region` | grammar |
| 443 | `a term quadratic in mean velocity gradient` | `a term quadratic in the mean velocity gradient` | grammar |
| 443 | `but acts on the mean flow the effect on the film is discussed` | `but acts on the mean flow; the effect on the film is discussed` | grammar |
| 446 | `In the SST model the length scale` | `In the SST model, the length scale` | grammar |
| 446 | `but not that of $\omega$ \citea{langtry2009}.` | `but not that of $\omega$ \cite{langtry2009}.` (parenthetical citation) | LaTeX |
| 459 | `\label{turb_prandtl}` | `\label{sec:turb_prandtl}` | LaTeX |
| 460 | `%use \cite{kohli2005} when describing ho simulation Pr_t is calculated` | Delete drafting comment | LaTeX |
| 462 | `The turbulent Prandtl number ($Pr_t$) in the DNS` | `The $Pr_t$ in the DNS` (third definition; already defined in line 196) | rule |
| 462 | `following the method in \citea{kohli2005} and the comparison of the RANS and LES to the DNS are shown` | `following the method of \citea{kohli2005}, and the comparison of the RANS and LES with the DNS is shown` | grammar |
| 462 | `$Pr_t$ cannot me measured there` | `$Pr_t$ cannot be measured there` | spelling |
| 462 | `masked in grey.The RANS setting` | `masked in grey. The RANS setting` | LaTeX |
| 462 | `across $x/D$ 4-20 with the average above $z_x$ being  to large` | `across $x/D$ of 4--20, with the average above $z_x$ being too large` | spelling / units |
| 462 | `The value is the most missmatched` | `The value is most mismatched` | spelling |
| 465 | `)ver the volume above $z/D=0.3$` | `Over the volume above $z/D=0.3$` | spelling |
| 465 | `over $x/D$ of 4-10 and $\sim0.43$ over $x/D$ of 10-20` | `over $x/D$ of 4--10 and $\sim0.43$ over $x/D$ of 10--20` | units |
| 465 | `the value of $\sim0.5$ for free shear` | `the value of $\sim0.5$ for free shear flows` | grammar |
| 465 | `distance from the hole so a constant $Pr_t$ chosen to match one part is wrong fro the other` | `distance from the hole, so a constant $Pr_t$ chosen to match one part is wrong for the other` | spelling / grammar |
| 465 | `because because it resolves` | `because it resolves` | spelling |
| 469 | `in the RANS 50M each changing on input of the baseline 50M RANS simulation` | `in the RANS 50M, each changing one input of the baseline RANS 50M` | spelling / naming |
| 469 | `over $x/D$ of 4-20` | `over $x/D$ of 4--20` | units |
| 469 | `respectively and discussed` | `respectively, and are discussed` | grammar |
| 472 | `over $x/D$ 4-20 and the centreline and mid pitch $\eta$ measures the spread` | `over $x/D$ of 4--20, and the centreline and mid-pitch $\eta$ measure the spread` | units / grammar |
| 472 | `A simulation was run which lowered $Pr_t$ ... to $0.5$, $0.4$ and $0.3$ over the hole domain` | `Simulations were run which lowered $Pr_t$ ... to 0.5, 0.4 and 0.3 over the whole domain` | spelling / grammar |
| 472 | `Following this two further simulations` | `Following this, two further simulations` | grammar |
| 475 | `Just a lower $Pr_t$ moves` | `A lower $Pr_t$ alone moves` | rule (informal) |
| 475 | `only $9\,\%$ different of the DNS` | `only $9\,\%$ different from the DNS` | grammar |
| 475 | `the mid pitch stays zero and the lateral profile is still to narrow` | `the mid-pitch $\eta$ stays near zero and the lateral profile is still too narrow` | spelling / grammar |
| 475 | `The total recovery of $\eta$ saturates at $41-58\,\,\%$` | `The total recovery of $\etab$ saturates at 41--58\,\%` | units |
| 475 | `$51\,\,\%$`, `$43\,\,\%$`, `$28\,\,\%$` | `$51\,\%$`, `$43\,\%$`, `$28\,\%$` | units |
| 489-506 | `0\,\,\%`, `41\,\,\%` ... `92\,\,\%$^b$` (Table 4, 17 cells) | `\,\%` in every cell | units |
| 489-504 | `\Pr_t` (Table 4) against `$Pr_t$` in the text | One form, see section 2 | LaTeX |
| 522 | `The heat diffusivity of the the 193M DNS at the edges of the film are highly anisotropic which` | `The heat diffusivity of the 193M DNS at the edges of the film is highly anisotropic, which` | spelling / grammar |
| 522 | `was therefore imposed in RANS firstly, in the whole domain and secondly, in the film only($x/D\geq3$) with SST stresses kept` | `was therefore imposed in the RANS, first in the whole domain and second in the film only ($x/D\geq3$), with the SST stresses kept` | grammar / LaTeX |
| 522 | `Furthermore, two published heat flux models HF.1, ... were run alongside.` | See section 3 | grammar |
| 525 | `Imposed in the whole domain the DNS heat flux recovers $72\,\%$ of the $\eta$ deficit but over spreads the film` | `Imposed in the whole domain, the DNS heat flux recovers $72\,\%$ of the $\etab$ deficit but over-spreads the film` | grammar / spelling |
| 525 | `elevated mid pitch effectiveness as the mismatch of the mean DNS heat flux and the the mean velocity` | `elevated mid-pitch effectiveness; the mismatch between the mean DNS heat flux and the mean velocity` | spelling / grammar |
| 525 | `Imposed in the film only, it follows ... does \autoref{fig:apost} (b) and in the lateral profile \autoref{fig:apost} (c).` | See section 3 | grammar |
| 525 | `against 0.024 in the 193M DNS  seen in` | `against 0.024 in the 193M DNS, as seen in` | grammar |
| 525 | `The models do however help match the lateral profile of the film closer to the DNS particularly at the centreline` | `The models do, however, bring the lateral profile of the film closer to the DNS, particularly at the centreline` | grammar |
| 527 | `%claude the experimental points should be on top as they dissapear behind the rest right now` | Delete comment (addressed to an assistant) | LaTeX |
| 537 | `The QCR of \citea{spalart2000} (quadratic constitutive relation) adds` | `The QCR of \citea{spalart2000} adds` (QCR already defined in line 443) | rule |
| 537 | `the normal stress anisotropy` | `the normal-stress anisotropy` (as in line 443) | spelling |
| 540 | `On its own QCR recovers` | `On its own, the QCR recovers` | grammar |
| 540 | `leaves the mid pitch unchanged` | `leaves the mid-pitch $\eta$ unchanged` | spelling |
| 540 | `over the $x/D$ 10-20 (0.212 vs 0.218) and is high near the hole` | `over $x/D$ of 10--20 (0.212 against 0.218) but is high near the hole` | units / rule (informal) |
| 540 | `The mid pitch $\eta$ is still very close to zero` | `The mid-pitch $\eta$ is still close to zero` | spelling |
| 543 | `The imposed stresses on their own don't make up the deficit.` | `The imposed stresses on their own do not make up the deficit.` | rule (contraction) |
| 543 | `have a $\BR$ $11\,\%$ below that of the base` | `have a $\BR$ that is $11\,\%$ below that of the base` | grammar |
| 543 | `so their centreline is not at the blowing ratio of the base` | `so these runs are not at the blowing ratio of the base` | grammar |
| 543 | `a share of $-30\,\%$ making the prediction worst` | `a share of $-30\,\%$, making the prediction worse` | grammar |
| 545-546 | Commented-out subsection `%\subsubsection{Intermittency behind the Hole}` | Delete before submission, or restore (Table 4 row 495 still lists the run) | LaTeX |
| 549 | `The corrections conducted above were done at at $\BR\sim1.5$, to test if they carried to others a RANS sweep ...` | See section 3 | spelling / grammar |
| 549 | `The $Pr_t=0.4$ near the hole, the QCR with $Pr_t=0.4$, HF.1 and GGDH were run` | `The runs with $Pr_t=0.4$ near the hole and with QCR and $Pr_t=0.4$, and the HF.1 and GGDH models, were run` | grammar |
| 549 | `The two former runs were the best performing alterations to the baseline RANS found in this study set from the 193M DNS` | `The former two runs were the best-performing changes to the baseline RANS found in this study, set from the 193M DNS` | grammar |
| 549 | `The two latter models` | `The latter two models` | grammar |
| 549 | `All runs give a mid-pitch likely due to the difference in approach boundary layer\\` | Unfinished sentence; see section 3 | grammar |
| 552 | `No tested setting completely restore the coolant` | `No tested setting completely restores the coolant` | grammar |
| 552 | `Using \autoref{fig:general} (a) we can rank the runs my their mean absolute error` | `Using \autoref{fig:general}(a), the runs are ranked by their mean absolute error` | rule / spelling |
| 552 | `at $\BR=3$  with a mid pitch that is always $\sim18\%$ of.` | Unfinished; see section 3 | grammar / units |
| 552 | `an error of $28\,\%$ with its centre line errors too high` | `an error of $28\,\%$, with its centreline $\eta$ too high` | spelling / grammar |
| 552 | `The mid pitch always remains too low for every $\BR$` | `The mid-pitch $\eta$ remains too low at every $\BR$` | spelling / grammar |
| 552 | `The error in GGDH is $23\,\%$ with a centreline is within $21\,\%$` | `The error of GGDH is $23\,\%$, with a centreline within $21\,\%$` | grammar |
| 552 | `So its error in $\etab$, $54\,\%$ low at $\BR=3.0$, lies mainly away from the centreline and at the film edge and mid pitch.` | `Its error in $\etab$, $54\,\%$ low at $\BR=3.0$, therefore lies mainly away from the centreline, at the film edge and mid-pitch.` | rule (informal) / grammar |
| 552 | `$11$-$31\,\%$ low` | `$11$--$31\,\%$ low` | units |
| 555 | `Overall the QCR with $Pr_t$ is the best performing out of the corrections tested` | `Overall, the QCR with $Pr_t=0.4$ is the best-performing of the corrections tested` | grammar |
| 555 | `over $x/D$ of 4-20` (twice) | `over $x/D$ of 4--20` | units |
| 555 | `changes the mean flow leaving $\mu_{eff}$ unchanged` | `changes the mean flow while leaving $\meff$ unchanged` | grammar / LaTeX |
| 555 | `At $\BR=1.5$ on the 50M mesh the QCR reduces` | `At $\BR=1.5$ on the 50M mesh, the QCR reduces` | grammar |
| 555 | `The corrections works best because its two parts` | `The correction works best because its two parts` | grammar |
| 558 | `over a zero pressure gradient flat plat` | `over a zero-pressure-gradient flat plate` | spelling |
| 561 | `For scale resolving simulations from the 20M cell LES upwards, the span averaged effectiveness` | `For scale-resolving simulations from the 20M LES upwards, the span-averaged effectiveness` | spelling / naming |
| 561 | `with the low FST experiment` | `with the low-FST experiment` | spelling |
| 565 | `turbulence carries more coolant out of the near wall layer for $x/D>4.5$ while in the RANS it never does` | `turbulence carries more coolant than the mean flow out of the near-wall layer for $x/D>4.5$, while in the RANS it never does` | grammar |
| 567 | `the inability of the coolant to spread resulting in a film` | `the inability of the coolant to spread, resulting in a film` | grammar |
| 569 | `In the near wall layer the RANS eddy viscosity is $\sim0.6$ of the 193M DNS sue to` | `In the near-wall layer, the RANS eddy viscosity is $\sim0.6$ times that of the 193M DNS due to` | spelling / grammar |
| 569 | `Away from the near wall there is good agreement.` | `Away from the near-wall layer, there is good agreement.` | grammar |
| 571 | `is well below the RANS sitting at $0.14-0.43$ compared to $0.9$` | `is well below the RANS setting, at 0.14--0.43 compared to 0.9` | spelling / units |
| 571 | `highly anisotropic which no corrected scalar $Pr_t$ set in RANS can provide` | `highly anisotropic, which no corrected scalar $Pr_t$ set in RANS can provide.` (full stop missing) | grammar |
| 573 | `and raises $\etab$ while the lower $Pr_t$` | `and raises $\etab$, while the lower $Pr_t$` | grammar |
| 573 | `does not show that the exact film profile predicted` | `does not show that the exact film profile is predicted` | grammar |

## 2. Consistency choices

One form per term. The lines listed are those that use a different form.

| Term | Recommended form | Lines with another form |
|---|---|---|
| centreline | `centreline` (22 lines) | `centre line`: 228, 552 |
| mid-pitch | `mid-pitch` (10 lines; also add the quantity, "mid-pitch $\eta$", where it is missing) | `mid pitch`: 339, 342 (twice), 345, 472, 475, 525, 540 (twice), 552 (three times) |
| wall-normal (adjective) | `wall-normal` | `wall normal`: 200, 213, 228, 395, 412 (twice), 443 (twice) |
| span-averaged | `span-averaged` | `span averaged`: 122, 207, 561; `spanwise effectiveness`: 241; `volume averaged`: 430 |
| scale-resolving / scale-resolved | `scale-resolving` for the simulation type; `scale-resolved` only if a second form is wanted | `scale resolving`: 119, 244, 336, 561; `scale resolved`: 339, 342, 348 (twice) |
| upwash | `upwash` | `up-wash`: 403; `up wash`: 409 |
| over-predict / under-predict / over-spread | hyphenated, the only correct form already in the file (`under-predicts`, line 200) | `over predict(s/ed)`: 182, 188, 196, 200; `under predict`: 182; `over spreads`: 200, 525 |
| free stream (noun) / free-stream (adjective) | as in the nomenclature (lines 142, 173) | `free stream` as adjective: 185, 231, 247; `freestream`: 231, 250 |
| near-wall (adjective) | `near-wall` | `near wall`: 200, 391, 565, 569 |
| length scale | `length scale` (7 lines) | `length-scale`: 122 |
| heat-flux (adjective) / heat flux (noun) | `heat-flux model` | `heat flux model(s)`: 200 ("anisotropic heat flux model"), 522 |
| zero-pressure-gradient (adjective) | hyphenated before a noun; `zero pressure gradient` as a noun phrase (207, 231) | 185, 558 |
| large-eddy simulation | `large-eddy` (keywords, line 112) | `Large eddy simulations`: 185 |
| low-FST (adjective) | `low-FST` (342) | `low FST`: 339, 508, 561 |
| pitchwise | `pitchwise` | `pitch wise`: 342 |
| damping | `damping` | `dampening`: 443 |
| $x/D$ range | `$x/D$ of 4--20` (author's more frequent form, and en dash) | `$x/D$ 4-20` and similar: 244, 339, 371, 392, 412, 433, 443, 462, 472, 540; Table 4 header line 487 (`$x/D$ 4--20`, `$x/D$ 10--20`) is acceptable in a table |
| Ranges | en dash `--` | hyphen: 119 (`5-193`), 122 (`0.55-0.67`), 200 (`0.5-1`, `2D-4D`), 244 (`6-8`, `4-20` twice), 280 (`0.2-0.46`), 339 (`2-4`, `4-10`, `10-20`), 371, 392, 412, 433, 443, 462, 465 (twice), 469, 472, 475 (`41-58`), 540, 552 (`11`-`31`), 555 (twice), 571 (`0.14-0.43`) |
| Percent spacing | `\,\%` | `\,\,\%`: 122, 188, 200, 475 (four times), Table 4 lines 489-502 and 506; `\%` with no space: 552 (`18\%`) |
| Units | value in math, unit in roman after a thin space, as line 231 does for $\rho_\infty$: `$7.75$\,mm` | 228 (`7.75mm`), 231 (`80,000Pa`, `300K`), 247 (`81110Pa`, `199K`), 392 (`5.7gs^{-1}`), 406 (`2gs^{-1}`) |
| Turbulent Prandtl number | one macro, e.g. `\newcommand*{\Prt}{\mathit{Pr}_t}` to match `\Reth`, or `\Pr_t` throughout. `$Pr_t$` in math italic reads as $P\cdot r$ | `$Pr_t$`: 119, 122, 196, 200, 214, 400, 412, 462, 465, 472, 475, 522, 537, 540, 549, 552, 555, 571, 573; `\Pr_t` / `\Pr\nolimits_t`: 162, 194, 382, 455, 489-498 |
| Macros defined in the preamble | `\BR`, `\DR`, `\Reth`, `\Tu`, `\St`, `\Uinf`, `\meff`, `\Leff`, `\deta` | `$BR$`, `$DR$`: 241; `Re_\theta`: 119, 207, 231 (twice), 244; `$Tu$`: 231, 339 (twice); `$St$`: 336; `U_\infty`: 250, 327, 371; `\mu_{eff}`: 348 (twice), 352, 555; `L_{eff}`: 433; `\Delta_{mesh}/\eta_{K,193}`: 292 (three times) |
| Roman sub/superscripts | `\mathrm{}` for labels: `\Delta_{\mathrm{mesh}}`, `\kappa_{\max}`, `\gamma_{\mathrm{mid}}`, `J^{\mathrm{t}}_{w,\mathrm{RANS}}` (as in the Figure 9 caption) | `\Delta_{mesh}`: 283, 292; `\kappa_{max}`: 288; `\gamma_{mid}`: 345; `J_{w,RANS}^t`, `J_w^t`, `J_w^m`, `J_{w,*}^s`: 403; `J_{y,RANS}^m`, `J_{y,RANS}^t`, `J_{y,DNS}^t`: 406; `($m$)`, `($t$)`: 400; `\mathit{RANS}`, `\mathit{DNS}`: 433 |
| Two-name hyphens | en dash: `Navier--Stokes`, `Kelvin--Helmholtz`, `$k$--$\omega$`, `$\gamma$--$\Reth$` (Table 1 already uses this) | 119 (three), 188, 203, 207, 244 (twice) |
| `\cos` | `\cos\theta` | `cos \theta`: 430, 433 (three times) |
| Cross-references | `\autoref` in text, captions and tables | `Equation~\ref`: 253; `Section~\ref`: 254; `Equations~\ref`, `Table~\ref`: 365, 374; `Eq.~\ref`: 378 (twice) |
| Panel references | one spacing, `\autoref{fig:x}(a)` or `\autoref{fig:x} (a)`; the file uses the spaced form throughout | none; keep one form |
| Citations | `\citea{key}` when the author is the subject; `\cite{key}` in parentheses; one `\cite{a,b}` for two keys | 185 (`Schtoder and Thole \cite{schroeder2014}` → `\citea`; `\cite{oliver2017}, \cite{oliver2019}`); 247 (`cite \citea`); 348 (`following \cite{wu2018}` → `\citea{wu2018}`); 446 (`\citea{langtry2009}` → `\cite`); 392 (`~\cite` while all others use a space; either is fine, keep one) |
| "DNS simulation", "LES ... simulations" | drop "simulation(s)" after DNS and LES, as the abbreviations contain the word | 119 (twice), 244, 283, 412, 430 |
| Placeholders | one form; `\textbf{X}` (371, 403, 406) | `$X$`: 433, 462; `$X\,\%$`: 561; `\textbf{X,0.45}`: 403 |
| Paragraph breaks | the file ends paragraphs with `\\`, a blank line and `\noindent`. Keep it or replace it everywhere with plain blank lines (asmeconf indents paragraphs; the `\\` before a blank line also raises underfull-box warnings). If kept: missing at 433→442; extra `\\` before a heading at 412 | 412, 433 |
| Tense in Methods | style guide: past tense for set-up. Lines 228 and 241-244 use the past; 231, 236, 247, 250, 272-292 mix in the present | not listed per sentence; owner's choice |
| Acknowledgements | line 588 `\section*{Acknowledgments}` is the American spelling and the section is empty. `Acknowledgements` is the British form; check whether ASME requires the template heading | 588 |

### Naming of the simulations

Fixed names: 193M DNS, 100M DNS, 50M ILES, 20M LES, RANS 50M, RANS 5M.

| Deviation | Lines |
|---|---|
| `50M RANS` | 213, 336, 352, 392, 400, 426, 469 |
| `320M LES` (should be 20M LES) | 244 |
| `193M cell DNS simulation`, `193M cell DNS mesh` | 119, 212 |
| `20M cell LES` | 122, 561 |
| `193 mesh` | 272 |
| `DNS/LES` | 339, 345, 348, 371 (Table 2 lines 380-381 use `LES/DNS`; acceptable in a table) |
| `the reference DNS` | 214 |
| `3DS` (solver, should be 3DNS) | 244 |

Shorthand after the full name: `the DNS` occurs 44 times in the body (lines 327-543), `the RANS` 38 times and `the LES` 4 times. In the Results all of them refer to the 193M DNS, the RANS 50M and the 20M LES. A sentence in Section 4 (Results) stating "In the following, DNS, LES and RANS refer to the 193M DNS, the 20M LES and the RANS 50M unless stated otherwise" would cover all of them. Two places mix full and short names in one sentence (403, 525) and read correctly.

## 3. Sentences that need more than a small fix

| Line | Current | Corrected |
|---|---|---|
| 122 | In the reference case, turbulence carries more coolant away from the wall compared to the mean flow when compared to RANS. | In the reference case, turbulence carries more coolant away from the wall than the mean flow, unlike in the RANS. |
| 182 | Shaped holes lower the exit momentum of ejected coolant reducing losses caused by lift-off and widens the coverage so they are able to achieve a higher adiabatic effectiveness ($\eta$) when compared to cylindrical holes \cite{bogard2006}. | Shaped holes lower the exit momentum of the ejected coolant, reducing losses caused by lift-off, and widen the coverage, so they achieve a higher adiabatic effectiveness ($\eta$) than cylindrical holes \cite{bogard2006}. |
| 244 | Convergence is measured though the fall of residuals by 6-8 decades to a level of $10^{-6}$ on all with the RANS 5M solution and RANS 50M solution agreeing in $\BR$ to within $0.06\,\%$ and $\etab$ averaged between $x/D$ of 4-20 to within $0.1\,\%$. | Convergence is measured through the fall of residuals by 6--8 decades to a level of $10^{-6}$ on all equations, with the RANS 5M and RANS 50M solutions agreeing in $\BR$ to within $0.06\,\%$ and in $\etab$ averaged over $x/D$ of 4--20 to within $0.1\,\%$. ("equations" is a guess for the missing noun after "on all") |
| 244 | Comparing the 193M DNS at 6TF and 10TF, between the two, $\BR$ changes by $0.07\,\%$ and $\etab$ over $x/D$ 4-20 by $0.36\,\%$ showing that by 6TF showing convergence of the time average statistics. | Between the 193M DNS at 6\,TF and at 10\,TF, $\BR$ changes by $0.07\,\%$ and $\etab$ over $x/D$ of 4--20 by $0.36\,\%$, showing that the time-averaged statistics are converged by 6\,TF. |
| 272 | Since a point count of a line must be propagated to neighbouring blocks as block boundaries must have the same number of points the mesh could be reduced to 13 classes which set the dimension for all blocks. | Since block boundaries must have the same number of points, the point count of a line must be propagated to neighbouring blocks, so the mesh lines could be reduced to 13 classes, which set the dimensions of all blocks. |
| 336 | The lobes in the scale resolving simulations have twice the cross sectional area when measured $2D$ along the metering centreline from the origin than the RANS so the RANS is able to recover more pressure in the diffuser. | Measured $2D$ along the metering centreline from the origin, the lobes in the scale-resolving simulations have twice the cross-sectional area of those in the RANS, so the RANS recovers more pressure in the diffuser. |
| 339 | Unlike the scale resolved simulations the RANS which is on average $21\,\%$ lower between $x/D$ 4-10 and $33\,\%$ lower between 10-20 as shown in \autoref{fig:etax} (a). | Unlike the scale-resolved simulations, the RANS is on average $21\,\%$ lower over $x/D$ of 4--10 and $33\,\%$ lower over 10--20, as shown in \autoref{fig:etax} (a). |
| 348 | To compare the RANS and scale resolved DNS/LES and effective eddy viscosity ($\mu_{eff}$) is defined following \cite{wu2018} that calculates a $\mu_{eff}$ that best fits the stress anisotropy ($a$) to the strain using, | To compare the RANS with the scale-resolved DNS and LES, an effective eddy viscosity ($\meff$) is defined following \citea{wu2018}, as the $\meff$ that best fits the stress anisotropy ($a$) to the strain, |
| 371 | The DNS/LES CRVP strength ($\Gamma/(U_\infty D)$) agree with each other and both are weaker than the RANS which agrees with previously reported results for SST type models in film cooling \cite{laroche2023}. | The CRVP strengths ($\Gamma/(\Uinf D)$) of the DNS and LES agree with each other, and both are weaker than that of the RANS, which agrees with previously reported results for SST-type models in film cooling \cite{laroche2023}. |
| 392 | The coolant is identified, by the scalar $c=(h_{0,\infty}-h_0)/\Delta h_0$, with $\Delta h_0=h_{0,\infty} h_{0,c}$, of the Favre-mean stagnation enthalpy, the compressible form of the dimensionless temperature taken as the coolant concentration in incompressible film cooling~\cite{ling2015}, and the coolant flux is the mass flux times $c$. | The coolant is identified by the scalar $c=(h_{0,\infty}-h_0)/\Delta h_0$ of the Favre-mean stagnation enthalpy, with $\Delta h_0=h_{0,\infty}-h_{0,c}$. This is the compressible form of the dimensionless temperature taken as the coolant concentration in incompressible film cooling \cite{ling2015}, and the coolant flux is the mass flux times $c$. |
| 406 | $J_{y,RANS}^t$ starts initially \textbf{X} times lower than  $J_{y,DNS}^t$ by $x/D=10$ the RANS turbulent outward sweep is 0.7 times that of the DNS with the values match towards the end of the domain at $x/D\sim 17.5$. | $J^{\mathrm{t}}_{y,\mathrm{RANS}}$ starts \textbf{X} times lower than $J^{\mathrm{t}}_{y,\mathrm{DNS}}$; by $x/D=10$ the RANS turbulent outward sweep is 0.7 times that of the DNS, and the values match towards the end of the domain at $x/D\sim17.5$. |
| 443 | The misalignment of the DNS below $z_x$ is caused by the wall that eddy viscosity models used in RANS cannot represent. | The misalignment of the DNS below $z_x$ is caused by the wall, an effect that the eddy-viscosity models used in RANS cannot represent. |
| 522 | Furthermore, two published heat flux models HF.1, an algebraic $Pr_t$ model by \citea{sandberg2018}, and the generalised gradient diffusion hypothesis (GGDH) in \citea{daly1970} were run alongside. | Furthermore, two published heat-flux models were run alongside: HF.1, an algebraic $Pr_t$ model by \citea{sandberg2018}, and the generalised gradient diffusion hypothesis (GGDH) of \citea{daly1970}. |
| 525 | Imposed in the film only, it follows the 193M DNS in the centreline within 0.03 at $x/D$ of 5, 10 and 20, its mid-pitch $\eta$ rises along the plate as that of the 193M DNS does \autoref{fig:apost} (b) and in the lateral profile \autoref{fig:apost} (c). | Imposed in the film only, it follows the 193M DNS on the centreline to within 0.03 at $x/D$ of 5, 10 and 20, its mid-pitch $\eta$ rises along the plate as that of the 193M DNS does (\autoref{fig:apost} (b)), and its lateral profile follows that of the 193M DNS (\autoref{fig:apost} (c)). |
| 549 | The corrections conducted above were done at at $\BR\sim1.5$, to test if they carried to others a RANS sweep across $\BR$ was conducted. | The corrections above were tested at $\BR\sim1.5$; to test whether they carry over to other blowing ratios, a RANS sweep across $\BR$ was conducted. |
| 549 | All runs give a mid-pitch likely due to the difference in approach boundary layer\\ | All runs give a mid-pitch $\eta$ [below the experiment: owner to complete], likely due to the difference in the approach boundary layer.\\ (the words after "mid-pitch" are missing; the sentence also repeats "No tested setting restores the coolant between the holes" of the same paragraph and line 552) |
| 552 | Its centreline is $1.5$ times that of the experiment at $\BR=0.5$ and $0.5$ times at $\BR=3$  with a mid pitch that is always $\sim18\%$ of. | Its centreline $\eta$ is 1.5 times that of the experiment at $\BR=0.5$ and 0.5 times at $\BR=3$, with a mid-pitch $\eta$ that is always $\sim18\,\%$ of the experimental value. ("the experimental value" is assumed for the missing object) |

## 4. Nomenclature and abbreviations (lines 126-175)

Abstract length: lines 119 and 122 contain 221 words (count of space-separated tokens, including inline math). The ASME
limit is 200 words, so about 21 words need to be removed. The comment in line 117 ("401 words") is out of date.

### Symbols used in the text but missing from the nomenclature

| Symbol | First use (line) | Suggested entry |
|---|---|---|
| $\alpha_y$, $\alpha_z$ | 412 | Lateral and wall-normal eddy diffusivity of the coolant |
| $J$ (with sub/superscripts) | 365, 395 | Coolant flux per unit length [kg\,m$^{-1}$\,s$^{-1}$] |
| $\phi$ | 378, 397 | Integrand of $J$ |
| $\kappa$ ($\kappa_{\max}$) | 288 | Wave number [m$^{-1}$] |
| $\omega$ | 446 (also in $k$--$\omega$) | Specific dissipation rate [s$^{-1}$] |
| $\Delta_{\mathrm{mesh}}$ | 283 | Grid size, $|V|^{1/3}$ [m] |
| $V$ | 288 | Cell volume [m$^3$] |
| $\nu$, $\mu$ ($\bar\mu$, $\mu_\infty$) | 231, 288 | Kinematic and dynamic viscosity |
| $Q$ | 304, 327 | Second invariant of the velocity gradient [s$^{-2}$] |
| $Re_x$ | 207 | Reynolds number based on $x$ |
| $f$ | 164 (in the $\St$ entry) | Frequency [Hz]; used in the nomenclature only |
| $N$, $N_{193}$, $\xi_m$, $m$ | 272-278 | Point counts and fractional point number (or leave them local to Section 2.2) |
| $A_m$, $\dot m_c$ | 233-236 | Metering area [m$^2$], coolant mass flow [kg\,s$^{-1}$] |
| $T_w$ | 238 | Wall temperature; subscript $w$ (wall) is not listed |
| $\Delta h_0$ | 392 | Stagnation-enthalpy difference |
| $u$, $v$, $w$ ($u_i$) | 190, 381 | Velocity components [m\,s$^{-1}$] |
| $\delta_{ij}$ | 190 | Kronecker delta |
| $\eta_{K,193}$, superscript $193$ | 283, 428 | Value of the 193M DNS |
| subscripts `mid`, `eff`, `m` (metering), `K` | 345, 154, 233, 152 | Add under "Superscripts and subscripts" |

Notation clashes: the superscript $a$ and subscript $b$ of $J^a_b$ (line 400) reuse the symbols $a$ (anisotropic
stress) and $b$ (normalised anisotropy) of the nomenclature. $\theta$ has two meanings (line 153, listed). $c$ is
both the concentration and the coolant subscript (listed).

### Entries present but not used in the text

| Entry | Line |
|---|---|
| $C_f$, skin-friction coefficient | 131 |
| $H$, shape factor | 133 |
| $p$, static pressure (only $p_{0,c}$, a stagnation pressure, appears, line 247) | 138 |
| $\theta$ as momentum thickness appears only inside $\Reth$ | 153 |

Entry wording: line 152 "Kolmogorov length" against "Kolmogorov length scale" in line 283; line 139 "Deviatoric mean
strain-rate tensor" against "traceless strain rate tensor" in line 352. Use one wording.

### Abbreviations

The nomenclature has no abbreviation list. Abbreviations used: CRVP, DNS, FST, GGDH, HF.1, HPC, HPT, HV, ILES, LES,
QCR, RANS, SST, TF, WALE (and the solver names 3DNS, STAR-CCM+). Add an "Abbreviations" heading or confirm that
definition in the text is enough for ASME.

| Item | Lines |
|---|---|
| Defined more than once in the body: $Pr_t$ | 196, 462 (also 119 in the abstract) |
| Defined more than once: QCR | 443, 537 |
| Defined more than once: $\etab$ | 182, 241 |
| Defined twice: RANS | 119 (abstract), 182 (body); acceptable, the abstract stands alone |
| Used before definition: $\VR$ | used 200, defined 203 |
| Used before definition: SST, LES, DNS | used in the abstract (119) without expansion; SST is expanded at 188 |
| Never defined: HPC | 280 |
| Never expanded: HF.1 | 503, 517, 522 (named model; line 522 describes it) |
| Never defined: $Q$ | 304, 327 |
| HV defined as plural ("vortices (HV)") but used as singular ("the HV wraps") | 327 |
| "horseshoe vortex" written out at 203 before the abbreviation is introduced at 327 | 203, 327 |

## 5. Items for the consistency review (not language)

- 244: "320M LES" in the list of simulations; Table 1 and every other line give 20M LES. For the consistency review.
- 244: "3DS" as the solver name; Table 1 and line 247 give 3DNS. For the consistency review.
- 327: "streamwise circulation ($\omega_x$)"; the nomenclature lists $\omega_x$ as streamwise vorticity. For the consistency review.
- 339 and 508: the experiment is cited as `schroeder2016b` in the text and `schroeder2014` in Table 4. For the consistency review.
- 345: "\autoref{fig:etax} (c) shows the DNS/LES $\eta$ rising from $x/D\sim10$"; the caption (line 321) gives mid-pitch $\eta$ in panel (d). For the consistency review.
- 391: "\autoref{fig:planes} (b) and (c)"; the Figure 5 caption (line 314) has no panel letters (rows: top, middle, bottom). For the consistency review.
- 391: "horizontal plane following $z_x$"; $z_x$ varies with $x$, so the top is a surface, not a plane. For the consistency review.
- 395: $J$ is called "mass flux per unit length" here and "coolant flux per unit length" in Table 2 and the Figure 9 caption. For the consistency review.
- 403: "\textbf{X,0.45} and \textbf{X} lower compared to the DNS": 0.45 reads as a ratio, not as an amount lower. For the consistency review.
- 403 and 565: turbulence exceeds the mean flux "from $x/D=4$" (403) and "for $x/D>4.5$" (565). For the consistency review.
- 403 and 567: equal contributions of upwash and concentration hold "for $x/D\geq10$" (403) but are stated without that limit in conclusion 4 (567). For the consistency review.
- 412: "Despite this, over the entire film $\alpha_y/\alpha_z$ is $\sim1$" follows a statement that the ratio is 1.7 to 3.6 at the edges. For the consistency review.
- 433: "as shown in \autoref{fig:meffsplit} (b)" for the region above $z_x$; the caption (line 439) gives (b) below and (c) above $z_x$. Line 433 "\autoref{fig:meffsplit} (a)" for the split below $z_x$; the caption gives the split in (a) and the factor ratios below $z_x$ in (b). For the consistency review.
- 433 and 569: the alignment factor is 2.5 to 1.7 (433) but "slightly offset" in conclusion 5 (569). For the consistency review.
- 422 and 424: the text names three factors (amount, length, alignment); Equation 12 also contains $\bar\rho$. For the consistency review.
- 465 and 571: regional $Pr_t$ of the DNS is $\sim0.24$ and $\sim0.43$ (465); conclusion 6 gives 0.14--0.43 (571); the abstract gives $\sim0.3$ (122). For the consistency review.
- 472 and 475: "over the hole domain" (472, read as "whole"); Table 4 says "whole domain". For the consistency review.
- 475: "(\autoref{fig:apost} (a))" for the centreline effectiveness; the Figure 14 caption (line 517) gives $\etab$ in (a) and no centreline panel. For the consistency review.
- 475: "the mid pitch stays zero"; Table 4 gives 0.010 at $x/D=20$ for $Pr_t=0.4$. For the consistency review.
- 495 and 545-546: Table 4 keeps the "$\gamma=1$ behind the hole" row, but the subsection that discussed it is commented out. For the consistency review.
- 549 and 555: "the QCR with $Pr_t=0.4$" (549) and "QCR with $Pr_t$" (555); Table 4 has two QCR + $Pr_t=0.4$ runs (whole domain, near the hole). Which one was swept is not stated. For the consistency review.
- 549 and 552: "No tested setting restores the coolant between the holes" (549) and "No tested setting completely restore the coolant at all blowing ratios" (552) repeat the same point. For the consistency review.
- 555: "It is the only correction tested that changes the mean flow leaving $\meff$ unchanged"; the imposed-stress runs (543) also act through the mean flow. For the consistency review.
- 196: "LES shows that the counter rotating vortex pair (CRVP) ... is over predicted by SST turbulence models" has no citation. For the consistency review.
- 51-55 (preamble): macros `\muNearLow`, `\muNearHigh`, `\Lnear`, `\cosNearStart`, `\cosNearEnd` are defined but the text writes the numbers directly (122, 433). For the consistency review.
