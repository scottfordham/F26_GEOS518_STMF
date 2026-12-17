# Can Arora-Boer dynamics recover observed vegetation communities in the NCA?

## 1. Introduction

Land managers need vegetation-monitoring products that support decisions about restoration, disturbance recovery, and the spread of invasive communities such as cheatgrass- or mustard-dominated states. Spatial simulations can explore the consequences of these decisions, but their usefulness depends on defining ecological states and estimating how those states change. State-and-transition simulation models represent landscapes through discrete states and transition pathways, while cellular automata additionally emphasize local spatial interactions ([Daniel et al., 2016](https://doi.org/10.1111/2041-210X.12597); [Balzter et al., 1998](https://doi.org/10.1016/S0304-3800(97)00202-0)). Connecting these frameworks to repeatable observations remains an important step toward operational vegetation forecasting. Spatial simulation is the downstream motivation for the present nonspatial experiment.

Fractional-cover products describe vegetation through components such as perennial grasses, annual grasses, and shrubs ([Allred et al., 2021](https://doi.org/10.1111/2041-210X.13564)). Managers also recognize communities: recurring vegetation assemblages observed through time that indicate both condition and management opportunity. The representation matters because a transition between communities may be easier to interpret than simultaneous changes in several cover variables. However, aggregation may discard differences that determine how vegetation subsequently responds. Community representations therefore need evaluation against simulated compositional trajectories, beyond their usefulness as map labels. Establishing that membership alone predicts transitions would require a subsequent study.

The Snake River Birds of Prey National Conservation Area in southwestern Idaho provides a relevant setting. Field-derived c-means communities and annual Sentinel-2 classifications distinguish perennial bunchgrass (PBG), exotic annual grass (EAG), big sagebrush (ARTR), non-ARTR shrub, and exotic-forb community types (Fordham et al., 2026). These observations provide a basis for investigating community persistence and replacement across a managed, disturbance-prone landscape. Related work supports deriving community concepts from monitoring observations and retaining soft affiliations where vegetation varies continuously ([Heller et al., 2022](https://doi.org/10.1016/j.rama.2022.03.009); [Enterkine et al., 2024](https://doi.org/10.1016/j.rse.2023.113853)).

This study profiles the Arora–Boer competition–colonization model and asks whether interactions among vegetation groups generate compositions resembling observed NCA communities. Arora–Boer simulates the fractional area occupied by interacting plant functional types ([Arora & Boer, 2006](https://doi.org/10.1175/EI170.1)). Many feasible starting configurations will be evaluated under shared, prescribed environmental regimes. Simulated compositions will be compared with field-derived community space to distinguish transient resemblance, convergence toward an observed community, and persistent model–observation mismatch. The intended contribution is an assessment of whether a simple process model reproduces the recurring vegetation combinations relevant to monitoring and management. Community classification supplies an independent observational reference, rather than predefined dynamical destinations that the model must reproduce.

## 2. Model description

### 2.1. A 0-D Box Model of plant functional type interactions

[Arora and Boer (2006)](https://doi.org/10.1175/EI170.1) developed a competition–colonization model for the changing fractional area occupied by plant functional types (PFTs). For the present model profile, its occupancy equations are treated as a zero-dimensional, spatially lumped box: one specified area contains vegetation fractions and bare ground, but their arrangement within that area is unresolved. State variables depend on time, not on horizontal coordinates. Colonization describes an increase in occupied area within the box, rather than an explicitly resolved dispersal front.

There are no horizontal advection or diffusion terms in this formulation. The broader coupled CTEM (Canadian Terrestrial Ecosystem Model) system also represents soil and canopy processes, so the box description applies specifically to the competition–colonization component examined here. It is important to consider that the competition-colonization model itself is foundational to these larger, process-based canopy/biomass/carbon models such as CTEM. The litter relationship introduced in section 5 is a separate observation-level approximation based on extensive field site observations. Multiple independently forced boxes could represent different sites without introducing transport between them.

For $N$ PFTs, $f_\alpha$ is occupied fraction and $f_B=f_{N+1}$ is bare fraction. The accounting constraint is $\sum_{\alpha=1}^{N+1}f_\alpha=1$. Competition transfers occupancy between vegetation types, mortality releases bare area, and establishment occupies available area. These are transfers of fractional area, not advective material fluxes or a carbon mass balance.

Figure 1 illustrates these processes for the four-PFT application described in section 5. Its purple arrows point from invader to displaced PFT: they indicate competitive influence, while occupied area transfers in the opposite direction, from the displaced type to the invader.


### 2.2. Competition, colonization, and mortality

For living PFTs ($\alpha=1,\ldots,N$), the general occupancy equation, reproduced from Arora and Boer's Eq. (7), is

$$
\frac{df_\alpha}{dt}
=\sum_{\beta=1}^{N+1}
\left(c_\alpha\varepsilon_{\alpha\beta}f_\alpha^bf_\beta
-f_\alpha c_\beta\varepsilon_{\beta\alpha}f_\beta^b\right)
-m_\alpha f_\alpha.
\tag{1}
$$

Here $c_\alpha$ is the unimpeded colonization rate, $m_\alpha$ mortality, and $\varepsilon_{\alpha\beta}$ relative invasion efficiency. The positive term gains area from other types or bare ground, and negative terms represent competitive displacement and mortality. Colonization and mortality rates have units of inverse time, while invasion efficiencies are dimensionless. PFTs are ordered by dominance, with subordinate types unable to invade dominant types. Allowed efficiencies range from zero to one, and self-replacement is excluded because it does not change occupied area. Regeneration can occupy available ground or replace a permitted competitor, which does not violate our conditions on self-replacement. Recruitment within an already occupied PFT fraction is unresolved (e.g. sagebrush recruitment in already invaded surfaces). In the illustrated hierarchy, shrubs cannot directly replace EAG, but can establish in space released by EAG mortality. The first efficiency index identifies the invader, so a purple arrow $i\to j$ corresponds to $\varepsilon_{ij}$. This creates a structured interaction matrix rather than unrestricted competition among every pair.

The exponent $b$ controls dependence on invader coverage. With $b=1$, invasion contains products of participating fractions. The full-interaction case, $b=0$, assumes broadly available propagules and permits establishment without a local parent population. Its equations become

$$
\frac{df_\alpha}{dt}
=c_\alpha\sum_{\beta=1}^{N+1}\varepsilon_{\alpha\beta}f_\beta
-f_\alpha\sum_{\beta=1}^{N+1}c_\beta\varepsilon_{\beta\alpha}
-m_\alpha f_\alpha.
\tag{2}
$$

Equation (2) is a specialization of Eq. (1). With prescribed rates, efficiencies, and dominance ordering, it is linear in the occupancy fractions. Prescribed seasonal rates produce a linear time-varying system. Feedback from vegetation state into rates, or state-dependent reordering, changes that characterization. Bare ground has no outgoing invasion process ($c_B=0$). Its balance, the original Eq. (5), is

$$
\frac{df_B}{dt}
=\sum_{\beta=1}^{N}
\left(m_\beta f_\beta-c_{\beta,B}f_\beta^bf_B\right).
\tag{3}
$$

Here $c_{\beta,B}=c_\beta$ and $\varepsilon_{\beta B}=1$: colonization of unoccupied area defines the unimpeded rate. Gray arrows from BG to PFTs represent this occupancy gain. Reverse arrows represent mortality. Together these equations conserve total area. Their equilibria and recovery trajectories depend on colonization, mortality, and the interaction assumption. Equilibrium coexistence is not itself evidence of alternative stable states. The prescribed rates and efficiencies determine the equilibrium composition.

### 2.3. Coupled processes and previous applications

In CTEM, colonization is calculated from productivity rather than universally prescribed as a constant. The original Eq. (13) is

$$
c_\alpha=\xi_\alpha\Lambda_\alpha\mathrm{NPP}_\alpha,
\tag{4}
$$

where $\xi_\alpha$ is inverse seedling biomass density and $\Lambda_\alpha$ the fraction of net primary productivity allocated to expansion. The original mortality decomposition, with PFT indices made explicit, is

$$
m_\alpha=m_{a,\alpha}+m_{g,\alpha}+m_{d,\alpha}+m_{b,\alpha}.
\tag{5}
$$

Its components represent intrinsic mortality, growth stress, disturbance, and bioclimatic intolerance. These links connect occupancy to physiological condition, succession, and disturbance recovery. The complete coupled model therefore has greater complexity than the prescribed-rate linear box.

[Arora and Boer (2006)](https://doi.org/10.1175/EI170.1) evaluated forest and savanna succession, including a Botswana simulation with coupled fire. [Melton and Arora (2016)](https://doi.org/10.5194/gmd-9-323-2016) subsequently evaluated CTEM competition globally. [Kou-Giesbrecht et al. (2024)](https://doi.org/10.5194/bg-21-3339-2024) used CLASSIC, a descendant framework, to compare prescribed and dynamically changing vegetation in future carbon-cycle projections. These studies establish previous applications of the framework rather than local validation for NCA vegetation.

### 2.4. Shrub representation and dryland relevance

[Shrestha et al. (2017)](https://doi.org/10.5194/bg-14-4733-2017) evaluated CLASS–CTEM over North America and identified missing shrub PFTs as a limitation contributing to underestimated vegetation coverage in the arid western United States. Their study motivates explicit shrub representation; it does not implement shrub dynamics. [Meyer et al. (2021)](https://doi.org/10.5194/bg-18-3263-2021) later introduced shrub PFTs into CLASSIC's physical and biogeochemical components. Their Low Arctic evaluation prescribed PFT fractions and assessed vegetation attributes and fluxes, rather than testing competitive shrub replacement. These provide an implementation precedent, not dryland shrub parameters, and both constrain the interactivity of a more complex species-interaction matrix.

## 3. Data needs

The experiment requires field composition, fixed community definitions, environmental conditions, and separate validation observations. Effective colonization and mortality rates will be estimated without reconstructing the complete coupled CLASS–CTEM system ([Arora & Boer, 2006](https://doi.org/10.1175/EI170.1)).

The six reported components remain BG, PBG, EAG, EF, shrubs, and litter. Four are living PFTs. Shrubs combine sagebrush and other shrubs, limiting discrimination between ARTR and non-ARTR communities. Field records must retain species identity, cover, coordinates, dates, and measurement protocols. NCA observations use top-canopy first hit only. Each point contributes its recorded first-hit PFT or surface category, without inferring vegetation beneath it. Trees, water, and noncolonizable surfaces will be masked consistently. Top-canopy estimates are selected for relevance to remote sensing, where nadir photos or scenes can only determine what the highest member of a point is, which underrepresents richness and fractional occupation of a given site. However, this assumption is consistent with larger national scale products assessing fractional cover area and its changes within a pixel (RAP, RCMAP, LANDFIRE).

Living-PFT occupancy will be compared directly with top-canopy first-hit proportions on the same modeled footprint. Model $f_B$ represents the remaining nonliving first-hit area, including exposed ground and litter where recorded. Litter follows Eq. (7), with the ground-category mapping constrained by first-hit accounting. If BG and litter exhaust retained nonliving categories, their sum must equal $f_B$. Compositions violating that partition will be reported as model mismatch, not corrected by renormalization. This representation omits understory cover and within-PFT density variation. No all-hit records or regressions to overlapping cover are required.

The community comparison requires fixed c-means scaling, transformations, prototypes, distance measure, and fuzzifier ([Schwämmle & Jensen, 2010](https://doi.org/10.1093/bioinformatics/btq534)). Compatible six-component prototypes will be defined from training field data, following observation-based community approaches ([Heller et al., 2022](https://doi.org/10.1016/j.rama.2022.03.009), [Enterkine et al., 2024](https://doi.org/10.1016/j.rse.2023.113853)). Annual Sentinel-2 classifications for 2016–2025 provide landscape community identity (Fordham et al., 2026). Classifier probabilities are not automatically fuzzy affiliations. Repeated field records provide compositional trajectories, while single visits primarily constrain community distributions.

Annual 30-m RAP cover ([Allred et al., 2021](https://doi.org/10.1111/2041-210X.13564)) and RCMAP cover ([Rigge et al., 2026](https://doi.org/10.5066/P138CYEL)) will provide external end-product comparisons over overlapping 2016–2025 observations. Both provide annual and perennial herbaceous, shrub, tree, litter, and bare-ground cover. RCMAP additionally separates sagebrush from other shrubs. Their broad herbaceous components do not directly separate EAG, EF, and PBG. Field species records will establish fixed life-history crosswalks, including annual versus perennial contributions within EF and unmodeled native vegetation. Only compatible aggregates will be compared. Units with substantial unmodeled vegetation will be excluded from product validation. Neither product will be interpreted as direct occupancy measurements or evidence identifying colonization and mortality mechanisms.

RAP and RCMAP will be analyzed separately to reveal product disagreement. Shared imagery and potentially overlapping training data limit their statistical independence. Frozen product versions, masks, dates, and aggregation to common monitoring units will be documented. Product uncertainty and classification error will qualify comparisons ([Olofsson et al., 2014](https://doi.org/10.1016/j.rse.2014.02.015)).

Daily gridMET conditions ([Abatzoglou, 2013](https://doi.org/10.1002/joc.3413)) will contextualize rate regimes. NIFC perimeters will screen fire-affected periods, excluded from the baseline. Inputs will be GeoTIFF rasters, CSV field tables, parameters, and community definitions. Outputs will include annual cover, occupancy, cover changes, memberships, community distances, and convergence diagnostics. Again, the closed 0-D box has initial fractions and prescribed rates, with no horizontal transport boundary conditions.

## 4. Calibration

Calibration will constrain process rates and the first-hit ground-category mapping without forcing simulations toward selected community labels. Parameters include baseline colonization and mortality for PBG, EAG, EF, and shrubs, permitted colonization efficiencies, coefficients relating vegetation abundance to litter, and selected environmental-rate relationships. The initial exponent remains $b=0$. Alternative dominance orderings will be explicit structural scenarios. A pooled shrub group includes sagebrush and other shrubs, but their competitive equivalence is an assumption to test rather than a result inherited from the original model.

[Arora and Boer (2006)](https://doi.org/10.1175/EI170.1) evaluated succession and recovery. [Melton and Arora (2016)](https://doi.org/10.5194/gmd-9-323-2016) and [Shrestha et al. (2017)](https://doi.org/10.5194/bg-14-4733-2017) evaluated PFT distributions. [Meyer et al. (2021)](https://doi.org/10.5194/bg-18-3263-2021) provides the shrub-implementation precedent described in section 2. Subsequent competition-colonization modelling will use these as starting points, with further perturbations to evaluate site trajectories under different conditions. Multiple starting parameter sets will assess sensitivity to fitting. RAP and RCMAP will remain withheld end-product benchmarks instead of calibration targets for mechanisms.

Because an instantaneous litter relationship neglects accumulation and decomposition memory, its errors will be evaluated separately from errors in competitive dynamics. Additionally, we are limited in this model to estimating litter as a linear combination of PFT occupied fractions. Qualitative field observations from six years of field observations suggest differences in litter structure and mass: mustard-derived litter appears low in volume but high in mass, tumbleweed-derived litter high in both volume and mass, and grass-derived litter high in volume but low in mass. These observations motivate this limitation rather than establish measured mass–volume relationships. The baseline does not resolve these differences in litter quality and structure. If litter coefficients cannot be constrained with available data, alternative plausible coefficients will be retained as a measure of uncertainty.

Within each environmental regime, all initial compositions will share one parameter set. Regimes will be justified by measured conditions or declared exploratory, not selected to recover community labels. Scaling every colonization and mortality rate equally preserves fixed-rate equilibria while changing recovery times. Static composition therefore cannot identify absolute rates. Temporal observations constrain timescales but may still leave colonization, mortality, and invasion efficiency confounded.

Field observations used to estimate parameters or define the community space will be separated from validation observations using spatial blocks and, where possible, withheld years or monitoring units. Fixed prototypes will define distances and affiliations for simulated and held-out samples. Matching tolerances will reflect within-community field variability and measurement uncertainty, rather than merely assigning every simulated point to its nearest cluster.

Evaluation will distinguish numerical convergence, agreement with held-out field composition, and external cover-product correspondence. Poorly identified parameters will remain uncertain. Model–product agreement will support annual output fidelity, but does not uniquely establish mechanisms or validate rates.

## 5. Numerical experiment design

### 5.1. Question and hypothesis

The experiment asks whether independently constrained multi-PFT dynamics reproduce observed NCA community composition and annual change. The hypothesis is that trajectories approach and persist within observed community neighborhoods while matching withheld annual cover changes better than a no-change baseline. Convergence alone is insufficient because it is expected under the positive-rate linear baseline. Alternative outcomes include transient resemblance, inaccurate change, or persistent mismatch. Community definitions remain observational targets, not prescribed destinations. If competition-colonization interactions can be reproduced by composition-based approaches from work in the NCA, this will serve as a preliminary indicator that remotely sensed changes in composition are representative of these species/PFT-specific interactions at a site. 

### 5.2. Six-component representation

The reported composition is

$$
\mathbf{x}(t)=\bigl[BG(t),PBG(t),EAG(t),EF(t),Shrub(t),L(t)\bigr].
\tag{6}
$$

PBG, EAG, EF, and shrubs participate in the Arora–Boer occupancy equations and correspond to top-canopy first-hit vegetation proportions. BG describes the exposed-ground category, distinguished from $f_B$ by the first-hit ground-category mapping. Litter is a dependent component, initially approximated as

$$
L(t)=\sum_{i\in\{PBG,EAG,EF,Shrub\}}\lambda_i f_i(t).
\tag{7}
$$

The fixed coefficients express effective litter contribution per occupied fraction and will be constrained to produce plausible cover. Plotted source shares are $\lambda_i f_i/\sum_j\lambda_j f_j$. These shares change with abundance even when the coefficients remain fixed. Equation (7) is a proposed linear abstraction of litter generation and is not an Arora–Boer equation. Litter does not colonize or compete as a plant and has no feedback on rates in this baseline, even though the 3-dimensional obstruction of colonizeable surfaces presumably has an effect on both colonization (can an individual access colonizeable bareground?) and mortality (obstructing incident light or pollination of individuals obstructed by litter). This formulation gives six reported components but fewer independent dynamical variables. It assumes immediate correspondence with vegetation abundance. An extension $dL/dt=\sum_i p_if_i-kL$ could represent production and loss with memory. The six components sum to one only when they exhaust the retained first-hit categories, with litter counted within nonliving area.

![Conceptual model of colonization and mortality in multi-PFT system](Figure1.svg)

*Figure 1. Purple arrows run from invader to displaced PFT. Widths and labels show illustrative replacement efficiencies. Gray arrows show colonization and mortality through model unoccupied area ($f_B$, labeled BG), distinguished from observed bare ground by the observation mapping. Dotted arrows show relative contributions to the linear litter proxy, $L=\sum_i\lambda_i f_i$ (Eq. 7). Litter percentages are source shares, not litter cover or coefficients. Node abundances and all weights are illustrative.*

### 5.3. Initial-condition and environmental ensembles

Figure 1 illustrates the exploratory hierarchy EAG > EF > shrubs > PBG, with reverse invasion excluded. Its weights and starting mixture are illustrative, and will also be perturbed. Fitted rates and efficiencies will determine trajectories, and alternative orderings will be structural scenarios of different vegetation community assemblages. Efficiencies alone do not determine final dominance.

For each prescribed rate regime, approximately 10,000 feasible starting occupancy configurations will be generated, including observed starting conditions and broadly sampled mixtures. Configurations will span BG-rich, PBG-, EAG-, EF-, and shrub-dominated conditions and intermediate mixtures. Derived litter values will be consistent with Eq. (7), not sampled independently. All starts within a regime will share rates, dominance ordering, and observation mapping. Fire and management changes will initially be excluded.

Fixed-rate runs will use annual matrix-exponential updates, preserving continuous-time rate interpretation. Seasonal runs will use monthly piecewise-constant updates, checked against half-month updates. Annual summaries will match the temporal support of each observational target. Positive-rate fixed regimes generally yield one equilibrium, while different regimes may yield different destinations. Initial duration will be 11 years, the period of our field data for the NCA, and extended as needed to diagnose convergence or with Landsat derived composition information.

A second experiment will impose seasonal colonization and mortality perturbations while retaining the same permitted interactions. Early establishment opportunities and later heat–moisture stress will modify rates without changing community definitions. Under repeated seasonal forcing, convergence will be assessed at the same phase of successive years. The destination may be a recurring annual trajectory rather than a fixed point. Seasonal rate effects are hypotheses motivated by temperature and water availability ([Roundy et al., 2018](https://doi.org/10.1002/ecs2.2417)). Cheatgrass could colonize earlier under favorable warm, wet conditions, before competing PFTs become active, yet experience higher mortality during subsequent drought.

![Convergence toward one community](Figure2.svg)

*Figure 2. Schematic two-dimensional projection of six-component composition space under one fixed-rate regime. Open circles mark starting compositions. Arrows approach a candidate model equilibrium (star), compared with an independently defined community prototype (diamond) and observed variation (shading and points). Convergence and agreement with the community are hypotheses to test. Positions and trajectories are illustrative. The shaded region is not a demonstrated basin of attraction.*

### 5.4. Comparison with observed community space

Simulated compositions will be assigned memberships using fixed field-derived classification settings:

$$
\mathbf{u}(t)=g\bigl(\mathbf{x}(t);\boldsymbol{\theta}_{\mathrm{FCM}}\bigr).
\tag{8}
$$

Here $g$ assigns fuzzy membership and $\boldsymbol{\theta}_{\mathrm{FCM}}$ contains the prototypes, transformations, metric, and fuzzifier ([Schwämmle & Jensen, 2010](https://doi.org/10.1093/bioinformatics/btq534)). Simulated membership is an evaluation representation and is not a replacement dynamics model. Distance to prototypes and observed within-community distributions will be evaluated alongside memberships. A point will not count as a match merely because one cluster receives its largest affiliation. Compatible six-component prototypes and rejection tolerances will be established before testing, with pooled shrubs limiting discrimination between the two observed shrub types. The fuzzy membership itself is more representative of both mixed pixels and mixed communities, since heterogeneous landscapes like sagebrush steppe are rarely composed of endmembers/end states.

Numerical convergence requires maximum absolute occupancy change below $10^{-5}$ across ten successive annual comparisons, assessed at matching seasonal phases. Duration will be extended up to 50 years before reporting unresolved convergence. Feasible perturbations around endpoints will test return behavior. Community agreement requires endpoints within the training-derived 95th-percentile distance of a community's field samples from its prototype, remaining there over the final ten years. Thresholds will be fixed before evaluation. For held-out dates, componentwise annual cover and change errors will be compared with persistence, which predicts unchanged initial cover. Field validation is primary. RAP and RCMAP comparisons will use compatible mapped components, annual increments, and uncertainty at common monitoring units. 

### 5.5. Interpretation and observational tests

Observed-window tests for 2016–2025 will use withheld field and satellite records at compatible dates. Attractor agreement, temporal persistence, and landscape prevalence remain distinct outcomes, assessing model asymptotes as a proxy for equilibrium conditions through time.

This extends Arora and Boer's succession and coexistence analyses by systematically varying starting configurations and evaluating the results in independently defined community space ([Arora & Boer, 2006](https://doi.org/10.1175/EI170.1)). The result would identify which observed PFT-dominated communities are consistent with the model under defensible conditions, and which require different forcing, additional processes, or finer vegetation representation. Recovery of multiple communities across regimes would support conditional ecological realism, not demonstrate multiple attractors within one unchanged linear system.


#### AI Use Disclosure: OpenAI GPT-6.1 Sol with medium effort was used to extract and embed equations from Arora & Boer, 2006, when producing the markdown. Conceptual models were iteratively designed using the same engine. The model also provided editorial input, but the work and ideas presented here are the author's. 

## References

Abatzoglou, J. T. (2013). Development of gridded surface meteorological data for ecological applications and modelling. *International Journal of Climatology, 33*(1), 121–131. [https://doi.org/10.1002/joc.3413](https://doi.org/10.1002/joc.3413)

Allred, B. W., Bestelmeyer, B. T., Boyd, C. S., Brown, C., Davies, K. W., Duniway, M. C., Ellsworth, L. M., Erickson, T. A., Fuhlendorf, S. D., Griffiths, T. V., Jansen, V., Jones, M. O., Karl, J., Knight, A., Maestas, J. D., Maynard, J. J., McCord, S. E., Naugle, D. E., Starns, H. D., Twidwell, D., & Uden, D. R. (2021). Improving Landsat predictions of rangeland fractional cover with multitask learning and uncertainty. *Methods in Ecology and Evolution, 12*(5), 841–849. [https://doi.org/10.1111/2041-210X.13564](https://doi.org/10.1111/2041-210X.13564)

Arora, V. K., & Boer, G. J. (2006). Simulating competition and coexistence between plant functional types in a dynamic vegetation model. *Earth Interactions, 10*(10), 1–30. [https://doi.org/10.1175/EI170.1](https://doi.org/10.1175/EI170.1)

Balzter, H., Braun, P. W., & Köhler, W. (1998). Cellular automata models for vegetation dynamics. *Ecological Modelling, 107*(2-3), 113–125. [https://doi.org/10.1016/S0304-3800(97)00202-0](https://doi.org/10.1016/S0304-3800(97)00202-0)

Daniel, C. J., Frid, L., Sleeter, B. M., & Fortin, M.-J. (2016). State-and-transition simulation models: a framework for forecasting landscape change. *Methods in Ecology and Evolution, 7*(11), 1413–1423. [https://doi.org/10.1111/2041-210X.12597](https://doi.org/10.1111/2041-210X.12597)

Enterkine, J., Caughlin, T. T., Dashti, H., & Glenn, N. F. (2024). Applied soft classes and fuzzy confusion in a patchwork semi-arid ecosystem: Stitching together classification techniques to preserve ecologically-meaningful information. *Remote Sensing of Environment, 300*, 113853. [https://doi.org/10.1016/j.rse.2023.113853](https://doi.org/10.1016/j.rse.2023.113853)

Fordham, S., Enterkine, J., Baun, C., Flores, A., Caughlin, T., & Glenn, N. (2026). *Ecosystem state observation with Sentinel-2 harmonic time series in SW Idaho National Conservation Area* [Poster presentation]. AGU26, December 10, B41N-2228.

Heller, A., Webb, N. P., Bestelmeyer, B. T., Brungard, C. W., & Davidson, Z. M. (2022). An inductive approach to developing ecological site concepts with existing monitoring data. *Rangeland Ecology & Management, 83*, 133–148. [https://doi.org/10.1016/j.rama.2022.03.009](https://doi.org/10.1016/j.rama.2022.03.009)

Kou-Giesbrecht, S., Arora, V. K., Seiler, C., & Wang, L. (2024). The impacts of modelling prescribed vs. dynamic land cover in a high-CO2 future scenario – greening of the Arctic and Amazonian dieback. *Biogeosciences, 21*, 3339–3371. [https://doi.org/10.5194/bg-21-3339-2024](https://doi.org/10.5194/bg-21-3339-2024)

Melton, J. R., & Arora, V. K. (2016). Competition between plant functional types in the Canadian Terrestrial Ecosystem Model (CTEM) v. 2.0. *Geoscientific Model Development, 9*, 323–361. [https://doi.org/10.5194/gmd-9-323-2016](https://doi.org/10.5194/gmd-9-323-2016)

Meyer, G., Humphreys, E. R., Melton, J. R., Cannon, A. J., & Lafleur, P. M. (2021). Simulating shrubs and their energy and carbon dioxide fluxes in Canada's Low Arctic with the Canadian Land Surface Scheme Including Biogeochemical Cycles (CLASSIC). *Biogeosciences, 18*, 3263–3283. [https://doi.org/10.5194/bg-18-3263-2021](https://doi.org/10.5194/bg-18-3263-2021)

National Interagency Fire Center (n.d.). *Wildland Fire Open Data* [Data portal]. Retrieved December 16, 2026, from [Wildland Fire Open Data](https://data-nifc.opendata.arcgis.com/)

Olofsson, P., Foody, G. M., Herold, M., Stehman, S. V., Woodcock, C. E., & Wulder, M. A. (2014). Good practices for estimating area and assessing accuracy of land change. *Remote Sensing of Environment, 148*, 42–57. [https://doi.org/10.1016/j.rse.2014.02.015](https://doi.org/10.1016/j.rse.2014.02.015)

Rigge, M. B., Bunde, B., & Postma, K. (2026). *Rangeland Condition Monitoring Assessment and Projection (RCMAP) fractional component time-series across western North America from 1985–2025* [Data set]. U.S. Geological Survey. [https://doi.org/10.5066/P138CYEL](https://doi.org/10.5066/P138CYEL)

Roundy, B. A., Chambers, J. C., Pyke, D. A., Miller, R. F., Tausch, R. J., Schupp, E. W., Rau, B., & Gruell, T. (2018). Resilience and resistance in sagebrush ecosystems are associated with seasonal soil temperature and water availability. *Ecosphere, 9*(9), e02417. [https://doi.org/10.1002/ecs2.2417](https://doi.org/10.1002/ecs2.2417)

Schwämmle, V., & Jensen, O. N. (2010). A simple and fast method to determine the parameters for fuzzy c-means cluster analysis. *Bioinformatics, 26*(22), 2841–2848. [https://doi.org/10.1093/bioinformatics/btq534](https://doi.org/10.1093/bioinformatics/btq534)

Shrestha, R. K., Arora, V. K., Melton, J. R., & Sushama, L. (2017). An assessment of geographical distribution of different plant functional types over North America simulated using the CLASS–CTEM modelling framework. *Biogeosciences, 14*, 4733–4753. [https://doi.org/10.5194/bg-14-4733-2017](https://doi.org/10.5194/bg-14-4733-2017)
