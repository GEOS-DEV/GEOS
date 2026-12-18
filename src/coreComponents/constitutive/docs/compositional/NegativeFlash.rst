Negative two-phase flash
------------------------

The negative flash is a robust, rigorous approach to solving the phase equilibrium problem using an Equation of State (EoS). 

Stability analysis
~~~~~~~~~~~~~~~~~~

Before executing a flash calculation, the model must ascertain if the homogeneous single-phase mixture is thermodynamically unstable at the specified pressure :math:`P` and temperature :math:`T`. This is performed via a tangent plane distance (TPD) analysis developed by Michelsen (Michelsen, 1982a; Michelsen, 1982b). The TPD assesses whether the Gibbs free energy of the mixture can be minimised by splitting into multiple phases. A phase with feed composition :math:`z` is stable if and only if:

.. math::
    g(\mathbf{y}) = \sum_{i=1}^{N_c} y_i \left( \ln y_i + \ln \phi_i(\mathbf{y}) - \ln z_i - \ln \phi_i(\mathbf{z}) \right) \ge 0

for any permissible trial composition :math:`\mathbf{y}`, where :math:`\phi_i` denotes the fugacity coefficient of component :math:`i`. 

To determine stability, testing is initiated from basic starting points using Wilson's K-values (Wilson, 1969; Whitson and Torp, 1981) to generate a lighter trial mixture (:math:`y_i = z_i / K_i`) and a heavier trial mixture (:math:`y_i = z_i K_i`). Wilson's K-values are defined as:

.. math::
    K_i = \frac{P_{ci}}{P} \exp \left( 5.37 (1 + \omega_i) \left( 1 - \frac{T_{ci}}{T} \right) \right)

where :math:`P_{ci}`, :math:`T_{ci}`, and :math:`\omega_i` are the critical pressure, critical temperature, and acentric factor of component :math:`i`, respectively.

The stationarity condition, :math:`\ln Y_i + \ln \phi_i(\mathbf{y}) - h_i = 0` (where :math:`h_i = \ln z_i + \ln \phi_i(\mathbf{z})` and :math:`Y_i` are unnormalized trial phase moles), is solved using successive substitution. If both initial states converge to a solution where :math:`g(\mathbf{y}) \ge 0`, the mixture is stable; otherwise, it is unstable.

Tangent-plane decision for one cubic equation of state
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For a water-free PR or SRK fluid, a positive trace in an otherwise pure feed can open a narrow coexistence interval.
If the total impurity fraction is below the square root of machine epsilon, GEOS tests the liquid and vapour cubic
roots and equilibrates the K-values at each endpoint of the Rachford--Rice balance. A sign change across the
endpoints brackets an interior vapour fraction. The flash differentiates this split on the same roots.
Exactly pure feeds retain the pure-fluid shortcut. When the dilute test cannot resolve the roots or the equilibrium
iteration, the general stability and flash procedure applies.

When the same cubic equation of state (``PengRobinson`` or ``SoaveRedlichKwong``) is given for both phases and no component is water, the decision is made with the modified tangent-plane distance of Michelsen (1982a):

.. math::
    tm(\mathbf{Y}) = 1 + \sum_{i=1}^{N_c} Y_i \left( \ln Y_i + \ln \phi_i(\mathbf{y}) - h_i - 1 \right), \quad \mathbf{y} = \mathbf{Y} / \textstyle\sum_i Y_i

With :math:`\tau = \texttt{stabilityThreshold} < 0`, the decision follows these rules, in order:

1. An iterate of any trial phase gives :math:`tm < \tau`: the mixture is unstable. A value of :math:`tm` below the threshold at any composition proves instability.
2. Otherwise, a converged stationary point away from the feed has :math:`\tau \le tm < -\tau`: the state lies on a phase boundary and the flash decides. A stationary point is away from the feed when the squared distance :math:`\sum_i (\ln y_i - \ln z_i)^2` exceeds :math:`\max(10^{-4}, -\tau)`. This distance never establishes instability; it only hands near-zero distances to the flash.
3. Otherwise, a trial phase does not converge: the flash decides, as before.
4. Otherwise the mixture is declared stable. This is the verdict of a finite search, not a proof.

``stabilityThreshold`` therefore also sets the half-width of the band around zero. With the default value the band only matters for nearly pure mixtures, whose distances are small throughout the two-phase window. Without it, the phase split would jump at the edge of the band, which can stall the Newton iterations of a flow simulation.

- Trial phases: :math:`z_i K_i` and :math:`z_i / K_i` with the stored K-values, the same with Wilson's K-values when they differ from the stored ones, and the uniform composition.
- Iteration: successive substitution, then a safeguarded Newton method in the variables :math:`\alpha_i = 2 \sqrt{Y_i}` with the exact Hessian (Michelsen and Mollerup, 2007). ``stabilityMaxIterations`` limits the iterations of each trial phase.
- Instability is decided on :math:`tm` alone, not on the closeness of a stationary point to the feed. Near-pure mixtures can therefore be recognised as unstable even when their phases differ by less than :math:`10^{-4}` in mole fraction, provided the negative tangent-plane distance exceeds the configured instability threshold in magnitude. Extremely narrow two-phase windows can remain unresolved at the default threshold. Newton iterations improve convergence near a critical point; they do not guarantee convergence at every state.
- When the mixture is stable, the absent phase carries the converged stationary point furthest from the feed. For a subcritical, nearly pure feed whose only trial reproduces the feed, GEOS can recover an opposite-root trial near the phase boundary. It accepts that trial on the homogeneous side when the endpoint residual magnitude lies within the change between the bubble and dew residuals.

Every other configuration (two different equations of state, ``SoreideWhitson``, a component named ``H2O`` or with the molar weight and critical temperature of water, the hydrocarbon flash of the immiscible-water model) uses the test described above, unchanged. In these configurations the distance to the feed still takes part in the decision.

Phase labeling
~~~~~~~~~~~~~~

If the stability test confirms a single stable phase, the two-phase flash calculation is bypassed. To appropriately label the single phase as liquid or vapour for relative permeability evaluations, the model utilises a "Li-temperature" correlation. This pseudo-critical temperature is weighted by the critical volumes (:math:`V_{ci}`):

.. math::
    T_{cp} = \frac{\sum_{i=1}^{N_c} T_{ci} V_{ci} z_i}{\sum_{i=1}^{N_c} V_{ci} z_i}

When the feed and incipient phase have distinct Li temperatures, the lower Li
temperature identifies the vapour. Otherwise the feed is labelled as vapour
when its Li temperature is below the fluid temperature or its molar volume
exceeds the cubic equation's pseudo-critical molar volume.

For a dry binary using the same cubic equation for both phases, the
Li-temperature fallback can assign vapour to a dense feed on the liquid side of
a bubble point. The model tests this case by following the Gibbs composition
curvature at fixed temperature and feed composition as pressure decreases.
A bounded search must bracket a zero of that curvature. At this isothermal
spinodal, a decrease in curvature toward the larger-molar-volume perturbation
indicates a liquid feed with an emerging vapour. The model assigns liquid in
that case. It keeps the Li-temperature fallback when the search cannot bracket
and resolve the spinodal or determine its orientation. The check uses the
stability verdict already computed by the tangent-plane test and takes the
feed as the equilibrium composition of the present phase.

Flash calculation
~~~~~~~~~~~~~~~~~

If the mixture is deemed unstable, the system must determine the phase split by ensuring thermodynamic equilibrium, meaning the fugacities in the liquid and vapour phases must be equal (:math:`\phi_{iL} = \phi_{iV}`). 

Based on the material balance and the equilibrium constants (:math:`K_i = y_i/x_i`), the mole fractions in the liquid (:math:`x_i`) and vapour (:math:`y_i`) phases are given by:

.. math::
    x_i = \frac{z_i}{1 + (K_i - 1)V}, \quad y_i = \frac{K_i z_i}{1 + (K_i - 1)V}

The vapour molar fraction, :math:`V`, is determined by solving the Rachford-Rice equation alongside the EoS:

.. math::
    F(V) = \sum_{i=1}^{N_c} (x_i - y_i) = \sum_{i=1}^{N_c} \frac{z_i(1 - K_i)}{1 + (K_i - 1)V} = 0

The flash algorithm:

1. Initialize: An initial set of K-values is chosen using Wilson's formula.
2. Solve for V: The Rachford-Rice equation is solved for the vapour fraction :math:`V` by bisection followed by Newton iterations. Newton starts at the last evaluated bisection point, together with its residual.
3. Compute compositions: The corresponding liquid (:math:`x_i`) and vapour (:math:`y_i`) mole fractions are computed.
4. Evaluate EoS: These compositions are used to calculate the component fugacity coefficients :math:`\phi_{iL}` and :math:`\phi_{iV}` via the Equation of State.
5. Check convergence: Convergence is reached when :math:`\sqrt{\sum_{i=1}^{N_c} r_i^2} < \epsilon` where :math:`r_i = \ln \phi_{iL} - \ln \phi_{iV} + \ln x_i - \ln y_i` is the log fugacity ratio of each present component.
6. Update K-values: If not converged, successive substitution updates the K-values as:

.. math::
    K_i^{(new)} = K_i^{(old)} \exp \left( r_i \right) = K_i^{(old)} \frac{x_i \, \phi_{iL}}{y_i \, \phi_{iV}}

The term "negative" flash arises because the algorithm temporarily permits the vapour fraction, :math:`V`, to converge to values slightly outside the physically meaningful bounds of :math:`[0, 1]`. This mathematical relaxation prevents the solver from getting artificially trapped at phase boundaries, vastly improving convergence robustness near the critical point or saturation envelopes. Upon convergence, if :math:`V` is negative or greater than unity, the system truncates to a single-phase solution.

Recovery of a flash that does not converge
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Near a critical point successive substitution converges linearly with a ratio close to one, and can stop at ``flashMaxIterations`` while its iterate is already close to the solution. For the configurations that use the tangent-plane decision (one cubic equation of state for both phases, no water), a flash that stops this way while still two-phase is continued by Newton steps on the Gibbs energy of the split, over the vapour mole numbers, with analytic fugacity derivatives. Each step keeps both phases present and must lower the Gibbs energy. A converged result is accepted only if it passes all of the following checks; otherwise nothing is changed and the existing sequence continues:

* physical phase fractions (strictly between zero and one) and finite, positive phase compositions;
* component material balance, :math:`z_i = L x_i + V y_i`, to 1e-12;
* fugacity equality, :math:`\| \ln f(y) - \ln f(x) \|_2` below ``flashTolerance``;
* distinct phases (largest composition difference at least 1e-10);
* a Gibbs energy of the split below that of the single phase. The direct comparison requires a relative margin of 1e-12, which is above the error left by the convergence test and the round-off of the evaluation.

At phase appearance the Gibbs reduction is second order in the emerging phase fraction and the direct difference can lose precision. When the tangent-plane test has established instability, recovery can check the Gibbs reduction against the tangent plane of the majority phase. This comparison integrates the chemical-potential change along the segment from the majority composition to the feed. The estimate must exceed both the difference between the quadrature estimates and the minority phase's fugacity residual bound. The converged split also needs a positive-definite Gibbs Hessian without a shift and a fugacity residual below the tighter of the requested tolerance and 1e-12.

A lower Gibbs energy than the single phase is an improvement over it, not a proof that the split is the global minimum of the Gibbs energy. A physical split that converges by successive substitution does not invoke recovery. Near a critical point the Gibbs energy is nearly flat along one direction, so the flash tolerance bounds the fugacity residual much more tightly than the vapour fraction (this holds for successive substitution as well).

For eligible fluids, a proven unstable mixture must return a physical, nontrivial split. A successful substitution status with an endpoint phase fraction or identical phase compositions is rejected. The all-positive-species trace reflash applies the same check before accepting its result. Recovery first uses the last substitution iterate; if that fails, it can use the saved initial k-values, which substitution may have collapsed. The bounded sequence uses the stored k-values, the incipient phase from stability, and fresh Wilson k-values.

If these attempts do not produce a split after instability has been proved, the existing error "Negative two phase flash failed to converge" is raised. A previous trivial result is never restored as success. The legacy endpoint fallback remains for configurations without a tangent-plane proof of instability. Defaults for stability and flash tolerances are unchanged.

Recovery of a short binary tie line
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For a dry binary using the same cubic equation of state for both phases, a
bounded local search can resolve a short tie line when the phase-amount flash
fails or when distinct stationary compositions have tangent-plane distances
within numerical resolution. The search brackets two zero crossings of the
isothermal Gibbs composition curvature. Newton steps then locate a common
tangent with endpoints on the two positively curved branches. Integrating
moments of the curvature retains the chemical-potential differences along a
short tie line, where direct subtraction loses precision.

Acceptance requires agreement with the endpoint fugacities and a feed Gibbs
energy above the common tangent. If the feed lies between the endpoints, the
lever rule supplies the phase fractions and the larger endpoint molar volume
identifies the vapour. If the feed lies just outside the tie line, a positively
curved feed can continue as a single phase when the stability test has found
no instability witness. This bounded search requires nearby spinodals on a
continuous Gibbs curve and a composition gap below 0.05. It leaves the
existing stability and flash paths in control when it cannot verify those
conditions.

The endpoint compositions depend on pressure and temperature at fixed
equilibrium. Their derivatives follow from differentiated fugacity equality,
and the phase-fraction derivatives follow from the lever rule. Those
derivatives may grow as the composition gap closes.

Recommendations
~~~~~~~~~~~~~~~

The negative two-phase flash is the recommended standard for rigorous compositional modelling of miscible gas injection, primary depletion of volatile oils, and scenarios where fluid compositions change drastically over time. An extended three-phase variant is available for immiscible water systems.

Parameters
~~~~~~~~~~~~~~~~

* ``stabilityThreshold``: Tangent plane distance below which a mixture is unstable (default: -1.0e-8). Unit: [dimensionless].
* ``stabilityTolerance``: Tolerance for stationarity in the stability test (default: 1.0e-8). Unit: [dimensionless].
* ``stabilityMaxIterations``: Maximum successive substitution steps for stability analysis. A zero or negative value skips the stability test (default: 300). Unit: [dimensionless].
* ``flashTolerance``: Convergence tolerance for the fugacity ratio error (default: 1.0e-8). Unit: [dimensionless].
* ``flashMaxIterations``: Maximum successive substitution steps for the flash solve (default: 300). Unit: [dimensionless].


Multicomponent phase appearance
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For dry mixtures with the same cubic EOS in both phases, the stability search can
converge to a distinct incipient composition whose tangent-plane distance lies
inside the numerical boundary band. For a fully present multicomponent feed, the
flash uses that composition to initialise a local Newton solve for log K and the
signed amount of the incipient phase. The equations enforce component balance
and equal phase fugacities. A small positive amount gives a physical split;
a negative amount continues the parent phase. The local solve checks the
residual, the phase separation, the signed step and the slope of the equilibrium
Rachford-Rice residual. It declines large steps or singular systems. When a
separate stability witness has already proved instability, recovery must return
a physical split. Normal phase-property and derivative calculations use the
accepted phase state.
