# Carbon storage in a CAM leaf

How can a leaf keep fixing CO₂ in daylight with its stomata closed?
Plants with crassulacean acid metabolism (CAM) can store carbon as malate
at night and release CO₂ from this store the next day. Use
[`CAMCarbonBalance`](@ref) to follow the stock and the atmospheric exchange
when the rates driving storage and release are known.

## One hour after dusk

Suppose fixation into storage is 2.5 µmol CO₂ m⁻² s⁻¹, of which 0.5
comes from respiration. The remaining 2.0 comes from the atmosphere.
These rates and the storage capacity are illustrative.

```@example cam_storage
using PlantBiophysics, PlantSimEngine, Dates

budget = CAMCarbonBalance(capacity=108_000.0)
leaf = CompositeModel(budget;
    status=Status(cam_fixation=2.5, cam_release=0.0, A_sc=0.0, R_dv=0.5),
    environment=(duration=Hour(1),),
)
run!(leaf)
s = only(model_objects(leaf)).status
(uptake=s.A, stored=s.malate, gain_outside_storage=s.carbon_gain)
```

In one hour the store gains 9,000 µmol CO₂ m⁻², while the leaf takes
up 7,200 µmol CO₂ m⁻² from the air. The 1,800 µmol CO₂ m⁻² difference
comes from leaf carbon already present before dusk.

## Two complete cycles

For changing inputs, a second PlantSimEngine model can supply the four
rates. Here it switches between two idealised phases. At night the leaf
fills its store. During the day the Calvin cycle takes up CO₂ released
from the store, with no external uptake.

```@example cam_storage
PlantSimEngine.@process "cam_example_forcing" verbose=false
struct TwoPhases <: AbstractCam_Example_ForcingModel end
PlantSimEngine.inputs_(::TwoPhases) = NamedTuple()
PlantSimEngine.environment_inputs_(::TwoPhases) = (night=false,)
PlantSimEngine.outputs_(::TwoPhases) = (
    cam_fixation=0.0, cam_release=0.0, A_sc=0.0, R_dv=0.0,
)
function PlantSimEngine.variable_contracts_(::TwoPhases)
    rate = PlantSimEngine.VariableContract(unit=:micromol_co2, basis=:surface_area,
        temporal=:second, aggregation=:rate, extent=:intensive)
    return (cam_fixation=rate, cam_release=rate, A_sc=rate, R_dv=rate)
end
function PlantSimEngine.run!(::TwoPhases, status, env, constants, context)
    status.cam_fixation = env.night ? 2.5 : 0.0
    status.cam_release = env.night ? 0.0 : 2.5
    status.A_sc = 0.0
    status.R_dv = env.night ? 0.5 : 0.0
    return nothing
end

hours = [(duration=Hour(1), night=mod(h, 24) < 12) for h in 0:47]
scene = CompositeModel(TwoPhases(), budget; environment=hours)
rows = collect_outputs(run!(scene; steps=48, outputs=:all); sink=nothing)
at(t, v) = only(r.value for r in rows if r.timestep == t && r.variable == v)
[(hour=t, stock=at(t, :malate), uptake=at(t, :A), release=at(t, :A_vc))
    for t in (12, 13, 24, 36, 48)]
```

Each dawn the store holds 108,000 µmol CO₂ m⁻². At dusk it is empty.
For a carbon budget, sum the net atmospheric flux `A` multiplied by each
interval's duration in seconds. Here all intervals last 3,600 seconds.

```@example cam_storage
uptake = sum(at(t, :A) * 3600 for t in 1:48)
gain = sum(at(t, :carbon_gain) * 3600 for t in 1:48)
@assert uptake ≈ gain + at(48, :malate) - budget.initial
uptake
```

The two-day total is 172,800 µmol CO₂ m⁻². Adding the daytime release
to this total would count carbon twice.

## Carbon balance and assumptions

The model uses the carbon balances of [Hartzell et al. (2018)](https://doi.org/10.1016/j.ecolmodel.2018.06.012),
[equations 6 and 7 in the preprint](https://arxiv.org/pdf/1804.10667#page=10).
The stock `malate` is the product of storage volume per leaf area and
vacuolar concentration. It counts releasable CO₂ equivalents per leaf
area. Converting measured titratable acidity to this stock requires a
separate assumption.

| Quantity | Meaning |
|:--|:--|
| `cam_fixation`, `cam_release` | Potential gross rates into and out of storage |
| `R_dv` | Respired CO₂ supplied to the storage pathway |
| `A_sc` | Net uptake directly from the atmosphere by the Calvin cycle, excluding `R_dv` and internal release |
| `A_sv` | Realised fixation into storage minus `R_dv` |
| `A_vc` | Realised release from storage, assumed fully refixed |
| `A` | Net atmospheric uptake, `A_sc + A_sv` |
| `carbon_gain` | Net gain outside the store, `A_sc + A_vc − R_dv` |

All rates are in µmol CO₂ m⁻² s⁻¹. Only `A_sc` may be negative among the
inputs. Supply `R_dv` once. When the store is full and cannot recapture
all the respired CO₂, the excess returns to the atmosphere through a
negative `A_sv`.

The rates are constant within an interval. If the stock reaches zero,
release is limited by the supply. At capacity, fixation is limited by
the space freed by release. The outputs report interval means. Each
leaf retains its own end-of-interval stock and satisfies
`Δmalate = (A − carbon_gain) × duration_in_seconds`.

With the [GPU executor](../simulation/several_objects_simulation.md#Run-the-same-leaves-on-a-GPU),
each work item reads the previous stock of its leaf and writes the new
stock once. A custom model that generates the four input rates needs its
own GPU method to run the whole scene in strict mode.

!!! note "Scope"
    The application supplies the timing and potential fluxes. The model
    omits the Photo3 oscillator, stomatal regulation and biochemical
    kinetics. Schedule the process once per physical interval outside
    iterative energy solves. Each call updates the store. A leaf should
    have a single writer for `A`.
