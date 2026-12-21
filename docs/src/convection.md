# Convection

Convection is the atmospheric process of rising motion because of positively
buoyant air parcels compared to its surroundings. In hydrostatic models
like the [primitive equation model](@ref primitive_equation_model) in SpeedyWeather.jl convection has to
be parameterized as the vertical velocity is not a prognostic variable
that depends on vertical stability but rather diagnosed to satisfy
horizontal divergence. Convection can be shallow and non-precipitating
denoting that buoyant air masses can rise but do not reach saturation
until they reach a level of zero buoyancy. But convection can also be
_deep_ denoting that saturation has been reached during ascent whereby
the latent heat release from condensation provides additional energy
for further ascent. Deep convection is therefore usually also
precipitating as the condensed humidity forms cloud droplets that
eventually fall down as convective precipitation.
See also [Large-scale condensation](@ref) in comparison.

## Convection implementations

Currently implemented are
```@example convection
using InteractiveUtils # hide
using SpeedyWeather
subtypes(SpeedyWeather.AbstractConvection)
```
which are described in the following. See [Parameterizations](@ref) for the general
parameterization interface these implement.

## [Simplified Betts-Miller convection](@id BettsMiller)

We follow the simplification of the Betts-Miller convection scheme
[Betts1986, BettsMiller1986](@citep) as studied by [Frierson2007](@citet).
The central idea of this scheme is to represent the effect of
convection as an adjustment towards a (pseudo-) moist adiabat
reference profile and its associated humidity profile. Meaning that
conceptually for every vertical column in the atmosphere we

1. Diagnose the vertical temperature and humidity profile of the environment relative to the adiabat up to the level of zero buoyancy.
2. Decide whether convection should take place and whether it is deep (precipitating) or shallow (non-precipitating).
3. Relax temperature and humidity towards (corrected) profiles from 1.

## Reference profiles

The dry adiabat is

```math
T = T_0 \left(\frac{p}{p_0}\right)^\frac{R}{c_p}
```

The temperature ``T`` of an air parcel at pressure ``p`` is determined by the
temperature ``T_0`` it had at pressure ``p_0`` (this can be surface but it does not have to be)
and the gas constant for dry air ``R = 287.04 J/K/kg`` and the heat capacity ``c_p = 1004.64 J/K/kg``.
The pseudo adiabat follows the dry adiabat until saturation is reached
(the lifting condensation level, often abbreviated to LCL), ``q > q^\star``.
Then it follows the pseudoadiabatic lapse rate

```math
\Gamma = -\frac{dT}{dz} = \frac{g}{c_p}\left[
    \frac{  1 + \frac{q^\star L_v  }{(1-q^\star)^2     R_d T_v}}{
            1 + \frac{q^\star L_v^2}{(1-q^\star)^2 c_p R_v T^2}}\right]
```

with gravity ``g``, heat capacity ``c_p``, the saturation specific humidity of the parcel ``q^\star``
(which is its specific humidity given that it has already reached saturation),
latent heat of vaporization ``L_v``, dry gas constant ``R_d``, water vapor
gas constant ``R_v``, and [Virtual temperature](@ref) ``T_v``.
Starting with a temperature ``T`` and humidity ``q = q^\star`` at the lifting condensation level
temperature aloft changes with $dT = -\frac{d\Phi}{c_p}(...)$ between two layers separated
``d\Phi`` in geopotential ``\Phi`` apart. On that new layer, ``q^\star`` is recalculated
as well as the virtual temperature ``T_v = T(1 + \mu q^\star)``. ``\mu`` is derived from
the ratio of dry to vapor gas constants see [Virtual temperature](@ref).
Note that the pseudoadiabatic ascent is independent of the environmental temperature
and humidity and function of temperature and humidity of the parcel only
(although that one starts with surface temperature and humidity from the environment).
Solely the level of zero buoyancy is determined by comparing the parcel's virtual
temperature ``T_v`` to the virtual temperature of the environment ``T_{v,e}`` at that level.
Level of zero buoyancy is reached when ``T_v = T_{v,e}`` but continues for ``T_v > T_{v,e}``
which means that the parcel is still buoyant. Note that the virtual temperature includes
the effect that humidity has on its density.

The (absolute) temperature a lifted parcel has during ascent (following its pseudoadiabat, dry and/
or moist, until reaching the level of zero buoyancy) is then taken as the reference temperature
profile ``T_{ref}`` that the Betts-Miller convective parameterization relaxes towards as a first guess
(with a following adjustment as discussed below). The humidity profile is taken as
``q_{ref} = RH_{SBM}\,q^\star(T_{ref})`` with a parameter ``RH_{SBM}`` (default ``RH_{SBM} = 0.7``)
of the scheme (Simplified Betts-Miller, SBM) that determines a constant relative humidity of
the reference profile, applied to the saturation humidity ``q^\star`` evaluated at the reference
temperature ``T_{ref}`` of that layer.

An illustration of adiabat reference line is below

![image](https://github.com/user-attachments/assets/ea8d8a0b-20c5-47cc-88ff-47112eeeb200)

## Entrainment

A real convective plume mixes with the environmental air around it as it rises, which dilutes
the parcel's temperature and moisture excess, reducing its buoyancy and moisture content and
generally shallowing convection compared to the undiluted ascent described above. The scheme
optionally applies this dilution at every level ``k`` during the ascent, after the dry or moist
adiabatic step:

```math
\begin{aligned}
T_p &\leftarrow (1 - \varepsilon_k) T_p + \varepsilon_k T_{e,k} \\
q_p &\leftarrow (1 - \varepsilon_k) q_p + \varepsilon_k q_{e,k}
\end{aligned}
```

with parcel temperature/humidity ``T_p, q_p``, environmental temperature/humidity at that level
``T_{e,k}, q_{e,k}``, and an entrainment rate ``\varepsilon_k \in [0, 1]`` that can vary by level.
Because ``\varepsilon_k`` is a mixing fraction *per model level* rather than a rate per unit
height, the resulting profile depends on the vertical resolution (`nlayers`): the same
`AbstractEntrainment` profile mixes in more environmental air over a coarser column, since each
level spans a larger part of the atmosphere. In the moist branch of the ascent, mixing happens
after condensation at that level, so the saturation adjustment (and thus the LZB and the
associated ``T_{ref}, q_{ref}`` at that level) already reflects the diluted parcel; the latent
heat implied by the change in ``q_p`` from mixing itself is not separately accounted for.

Available profiles, selected via the `entrainment` option of [`BettsMillerConvection`](@ref) or
[`BettsMillerDryConvection`](@ref):

```@example convection
subtypes(SpeedyWeather.AbstractEntrainment)
```

- `NoEntrainment` (the default for [`BettsMillerDryConvection`](@ref)): ``\varepsilon_k = 0``
  everywhere, reproducing the scheme exactly as described above with no dilution.
- `LinearEntrainment` (the default for [`BettsMillerConvection`](@ref), with
  `surface_entrainment = 0.5` and `σ_entrainment = 0.5`): ``\varepsilon_k`` ramps linearly from
  `surface_entrainment` at the surface (``\sigma = 1``) to zero at `σ_entrainment`, and is zero
  above that level.
- `ConstantEntrainment`: a single `entrainment_rate` applied at every level.

The wet scheme therefore entrains by default; pass `entrainment = NoEntrainment()` to
[`BettsMillerConvection`](@ref) to recover the undiluted scheme. The dry scheme defaults to
`NoEntrainment` and can opt in the same way, e.g.
`BettsMillerDryConvection(spectral_grid; entrainment = LinearEntrainment(spectral_grid))`.

## Parcel start

By default the parcel is lifted from the lowermost model layer, as in [Frierson2007](@citet). With many
layers that layer is only a few tens of metres thick and carries the surface-flux extremes. Once
rain has cooled it, a parcel lifted from it is no longer buoyant, even when the air above, which
feeds the storm, is unstable. The `parcel` option of [`BettsMillerConvection`](@ref) selects the
start level ``k_0`` and the parcel's temperature and humidity:

- `SurfaceParcel()` (the default): ``k_0`` is the lowermost layer, with its temperature and humidity, as in [Frierson2007](@citet). 
- `MostUnstableParcel(spectral_grid, σ_search = 0.8)`: ``k_0`` is the layer with the highest moist
  static energy ``h = c_pT + \Phi + L_vq`` (a proxy for the equivalent potential temperature) among
  the layers with ``\sigma \geq`` `σ_search`, i.e. within the lowest ~200 hPa. The lowermost layer is
  chosen on ties. This follows the Betts–Miller–Janjić scheme [Janjic1994](@cite) which lifts the parcel with the highest equivalent potential temperature within
  approximately the lowest 200 hPa.
- `MixedLayerParcel(spectral_grid, depth = 0.05)`: the parcel has the ``\Delta\sigma``-weighted mean
  potential temperature and humidity of the layers with ``\sigma \geq 1 -`` `depth`, and starts
  at the topmost of them. This follows the Zhang–McFarlane scheme [ZhangMcFarlane1995](@citet) in CAM7 (option
  `zmconv_parcel_pbl`, [Neale2021](@cite)).

The layers below ``k_0`` take no part in the convection. Their reference profiles are the
environment, ``T_{ref} = T`` and ``q_{ref} = q``, as above the level of zero buoyancy, so they
contribute exactly zero to the convective criteria and receive no tendencies. The convecting
column runs from ``k_0`` up to the level of zero buoyancy, and its σ-depth replaces
``\Delta\sigma_{LZB}`` in the corrections below. Imposing the reference profile on the layers below
``k_0`` (e.g. on a superadiabatic surface layer) would make ``\int (T_{ref} - T) d\sigma`` negative
and switch deep convection off. As for the surface parcel of [Frierson2007](@citet), the convecting
column includes the layers between ``k_0`` and the lifting condensation level. The
Betts–Miller–Janjić scheme instead adjusts only from cloud base, the model level just below the
lifting condensation level [Baldwin2002](@cite).

## First-guess relaxation

With the [Reference profiles](@ref) ``T_{ref}, q_{ref}`` obtained, we relax the actual
environmental temperature ``T`` and specific humidity ``q`` in the column

```math
\begin{aligned}
\delta q &= - \frac{q - q_{ref}}{\tau_{SBM}} \\
\delta T &= - \frac{T - T_{ref}}{\tau_{SBM}}
\end{aligned}
```

with the second parameter of the parameterization, the time scale ``\tau_{SBM}``.
By default (`resolution_scaling = true`) ``\tau_{SBM}`` is shortened in proportion to the grid spacing,
``\tau_{SBM} = `` `time_scale` ``\cdot 32/T`` for truncation ``T``, as for the
[horizontal diffusion](@ref diffusion): with the default `time_scale` of 4 hours, ``\tau_{SBM}`` is 4 hours at T32,
2 hours at T64, 1 hour at T128 and 15 minutes at T512. At higher resolution the resolved ascent removes instability
faster, so a fixed 4 hours lets the large-scale condensation take over the tropical rain. Use
`BettsMillerConvection(spectral_grid; resolution_scaling = false)` for ``\tau_{SBM}`` = `time_scale`
at all resolutions.
Note that because this is a first-guess relaxation, these tendencies are not actually
the resulting tendencies from this scheme. Those will be calculated in [Corrected relaxation](@ref).

Note that above the level of zero buoyancy no relaxation takes place ``\delta T = \delta q = 0``,
or, equivalently ``T = T_{ref}``, ``q = q_{ref}`` there.
Vertically integration from the level of zero buoyancy ``p_{LZB}`` to the surface ``p_0`` (so that
``dp > 0``, as ``p_{LZB} < p_0``) yields

```math
\begin{aligned}
P_q &= - \int_{p_{LZB}}^{p_0} \delta q \frac{dp}{g} \\
P_T &= \int_{p_{LZB}}^{p_0} \frac{c_p}{L_v} \delta T \frac{dp}{g}
\end{aligned}
```

``P_q`` is the precipitation in units of ``kg / m^2 / s`` due to drying (as a consequence of
the humidity tendency) and ``P_T`` is the precipitation in the same units due to warming
(as resulting from temperature tendencies). Note that they are the vertically difference
between current profiles and the references profiles, so if ``P_q > 0`` this would mean
that a convective adjustment to ``q_{ref}`` would release humidity from the column
through condensation, but ``P_q`` can also be negative. Consequently similar for ``P_T``.


## Convective criteria

We now distinguish three cases

1. Deep convection when ``P_T > 0`` and ``P_q > 0``
2. Shallow convection when ``P_T > 0`` and ``P_q \le 0``
3. No convection for ``P_T \le 0``.

Note that to evaluate these cases it is not necessary to divide by ``\tau_{SBM}`` in
the first-guess relaxation, neither are the ``1/g`` and ``\tfrac{c_p}{g L_v}``
necessary to multiply during the vertical integration as all are positive constants.
While this changes the units of ``P_T, P_q`` they can be reused in the following.

This is illustrated in the following

![image](https://github.com/user-attachments/assets/ec5dd0b8-b350-4412-920d-80c4ea9dbb4c)

## Deep convection

Following [Frierson2007](@citet), in order to conserve enthalpy we correct
the reference profile for temperature ``T_{ref} \to T_{ref, 2}`` so that ``P_T = P_q``.

```math
T_{ref, 2} = T_{ref} + \frac{1}{\Delta p c_p} \int_{p_0}^{p_{LZB}} \left[ c_p (T - T_{ref}) + L_v (q - q_{ref}) \right] dp
```

``\Delta p`` is the pressure difference ``p_{LZB} - p_0``.
The terms inside the integral are rearranged compared to [Frierson2007](@citet) to show
that the vertical integral in [First-guess relaxation](@ref) really only has to be computed once.

## Shallow convection

In the following we describe the "qref" scheme from [Frierson2007](@citet), which corrects
reference profiles for both temperature and humidity to guarantee that ``P_q = 0``,
i.e. no precipitation during convection. In that sense, shallow convection is
non-precipitating. Although shallow convection is supposed to be shallow
we do not change the height of the convection and keep using the ``p_{LZB}``
determined during the calculation of the [Reference profiles](@ref).

```math
\begin{aligned}
\Delta q &= \int_{p_{LZB}}^{p_0} (q - q_{ref}) dp \\
Q_{ref}  &= \int_{p_{LZB}}^{p_0} -q_{ref}~dp \\
f_q      &= 1 - \frac{\Delta q}{Q_{ref}} \\
q_{ref, 2} &= f_q q_{ref} \\
\Delta T &= -\frac{1}{\Delta p} \int_{p_{LZB}}^{p_0} (T - T_{ref}) dp \\
T_{ref,2} &= T_{ref} - \Delta T
\end{aligned}
```

This scheme is non-precipitating (``P_q = 0``) as derived below. ``P_q`` follows from the vertical integral of the moisture tendency ``\delta q``, which in this scheme is a relaxation towards ``q_{\text{ref,2}}`` (see [Corrected relaxation](@ref)).

```math
P_q = -\int_{p_{LZB}}^{p_0} \frac{\delta q}{g} \, dp = \int_{p_{LZB}}^{p_0} \frac{q - q_{\text{ref,2}}}{g \tau_{SBM}} dp
```

Inserting from above yields

```math
P_q = \int_{p_{LZB}}^{p_0} \frac{q - \left(1 - \frac{\Delta q}{Q_{\text{ref}}} \right) q_{\text{ref}} }{g \tau_{SBM}} dp = \frac{1}{g \tau_{SBM}} \int_{p_{LZB}}^{p_0} \left( q - q_{\text{ref}} + \frac{\Delta q}{Q_{\text{ref}}} q_{\text{ref}} \right) dp
```

The integral becomes
```math
\Delta q + \frac{\Delta q}{Q_{\text{ref}}} \int_{p_{LZB}}^{p_0}q_{\text{ref}} dp = \Delta q + \frac{\Delta q}{Q_{\text{ref}}} (- Q_{\text{ref}}) = 0
```

So this scheme is indeed non-precipitating, i.e. $P_q = 0$.

## Corrected relaxation

After the reference profiles have been corrected in [Deep convection](@ref)
and [Shallow convection](@ref) we actually calculate tendencies from

```math
\begin{aligned}
\delta q &= - \frac{q - q_{ref, 2}}{\tau_{SBM}} \\
\delta T &= - \frac{T - T_{ref, 2}}{\tau_{SBM}}
\end{aligned}
```

with ``\tau_{SBM} = 4h`` as default.

## Convective precipitation

The convective precipitation ``P`` results then from the vertical integration of the
``\delta q`` tendencies,
similar to [Large-scale precipitation](@ref).

```math
P = -\int_{p_{LZB}}^{p_0} \frac{\Delta t}{g \rho} \delta q\,dp
```

The integral is taken with sign over all layers: layers that moisten are fed by the water
removed from layers that dry, so ``P`` is the *net* column drying and the column water budget
(precipitation equals the loss of column water vapour) is closed exactly. Clamping each layer's
contribution to be non-negative instead would count the water that moistens a layer twice,
once as vapour and once as precipitation (see
[#1275](https://github.com/SpeedyWeather/SpeedyWeather.jl/issues/1275)). The result is
additionally multiplied by a deep-convection indicator so that ``P = 0`` for shallow convection,
where the qref correction already makes the column-integrated ``\delta q`` vanish up to rounding.

In the shallow convection case ``P=0`` due to the correction (and the indicator above) even though
in the first guess relaxation ``P<0`` was possible, but for deep convection ``P>0`` by definition.

### Convective snow

If the temperature of the lowermost model layer is below a `freezing_threshold` (default
``273.15\,K``), all of ``P`` falls as snow instead of rain for that column and time step,
controlled by the `snow` option (`true` by default). This is a single check on the layer the
parcel starts its ascent from, unlike [Large-scale condensation](@ref)'s falling-flux melt
cascade through intermediate layers: convective precipitation is generated and deposited within
the same time step rather than fluxed layer by layer, so there is no intermediate layer for it
to fall through and potentially melt in. The phase swap conserves total precipitation mass
(rain + snow is unchanged, only the partitioning between the two is affected), and shallow
convection produces neither since ``P = 0`` there regardless of temperature. With `snow = false`
all convective precipitation is always rain, recovering the previous behaviour.

## Dry convection

In the [primitive equation model](@ref primitive_equation_model) with humidity the [Betts-Miller convection scheme](@ref BettsMiller)
as described above is defined. Without humidity, a dry version reduces to the
[Shallow convection](@ref) case. The two different shallow convection schemes in
[Frierson2007](@citet), the "shallower" shallow convection scheme and the "qref"
(as implemented here in [Shallow convection](@ref)) in that case also reduce to
the same formulation. The dry Betts-Miller convection scheme is the default
in the primitive equation model without humidity.

