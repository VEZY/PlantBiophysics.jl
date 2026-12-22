module LeafMetalTests

using Test
import KernelAbstractions, Metal
include("scene.jl")
const PSE = PlantSimEngine
const EA = PSE.EnvironmentAPI

# The two cells start with identical weather, diverge, then swap conditions.
# A shared sample on the first step cannot determine the layout for later steps.
struct CanopyWeather{T} <: EA.AbstractEnvironmentBackend
    states::NTuple{2,T}
end
const CELLS = ((1, 1), (1, 2), (2, 1), (1, 1))
EA.base_step_seconds(::CanopyWeather) = 3600.
EA.get_nsteps(::CanopyWeather) = length(CELLS)
EA.environment_variables(weather::CanopyWeather) = propertynames(first(weather.states))
EA.bind_environment(::CanopyWeather, leaf::Object, ctx, config) = geometry(leaf).cell
function EA.sample(weather::CanopyWeather, cell, name::Symbol, time)
    return getproperty(weather.states[CELLS[Int(time)][cell]], name)
end

function spatial_scene(law)
    weather = CanopyWeather(ntuple(2) do i
        Atmosphere(T=(22., 25.)[i], Wind=1.5, P=101.3, Rh=0.65, duration=Hour(1))
    end)
    leaf(i) = Object(i; scale=:Leaf, geometry=(cell=i,),
        status=Status(aPPFD=900., Ra_SW_f=405., sky_fraction=0.8, d=0.03))
    return CompositeModel(leaf(1), leaf(2); environment=weather, applications=(
        ModelSpec(Monteith(maxiter=100); on=Many(scale=:Leaf),
            environment=Environment(provider=:canopy)),
        ModelSpec(Fvcb(α=0.24); on=Many(scale=:Leaf)),
        ModelSpec(law; on=Many(scale=:Leaf)),
    ))
end

function check_leaf_outputs(cpu, gpu, ids)
    for i in ids, name in keys(PSE.outputs_(Monteith()))
        expected = getproperty(final_state(cpu, i), name)
        actual = getproperty(final_state(gpu, i), name)
        atol = name === :H ? 1e-3 : 3e-4
        @test name === :iter ? actual == expected : isapprox(actual, expected; atol, rtol=2e-4)
    end
end

function compare_scene(law; n=131, overrides=(), photo=Fvcb(α=0.24), device=true)
    scene() = leaf_scene(law; n, overrides, photo)
    cpu = run!(scene(); steps=2, outputs=:all)
    gpu = run!(scene(); steps=2, outputs=:all, executor=PSE.GPU(), performance=true)
    counts = PSE.Advanced.runtime_performance(gpu).counts
    @test get(counts, :scheduled_gpu_batches, 0) == (device ? 2 : 0)
    cpu_outputs, gpu_outputs = outputs(cpu), outputs(gpu)
    @test keys(cpu_outputs) == keys(gpu_outputs)
    for (key, history) in pairs(cpu_outputs)
        # Only the parent owns the history of the accepted result.
        first(key) === :tree__energy_balance && continue
        @test isempty(history) && isempty(gpu_outputs[key])
    end
    for name in keys(PSE.outputs_(Monteith())), i in 1:n
        key = (:tree__energy_balance, ObjectId(i), name)
        expected, actual = cpu_outputs[key], gpu_outputs[key]
        @test length(expected) == length(actual) == 2
        @test first.(actual) == first.(expected)
        if name === :iter || !device
            @test last.(actual) == last.(expected)
        else
            @test all(isapprox.(last.(actual), last.(expected); atol=3e-4, rtol=2e-4))
        end
    end
    return gpu
end

@testset "Monteith energy balance on Metal" begin
    @test Metal.functional()
    @test !isnothing(Base.get_extension(PlantBiophysics, :PlantBiophysicsMetalExt))
    medlyn = Medlyn(0.03, 12.)
    constant = ConstantGs(0., 0.15)
    tuzet = Tuzet(0.03, 12., -1.5, 2., 30.)
    for law in (medlyn, constant, tuzet)
        compare_scene(law)
    end
    # Conductance laws require different inputs, so use separate templates.
    # Within one template, parameter overrides keep the same input contract.
    function mixed_scene()
        overrides = (Override(object=4, application=:photosynthesis, model=Fvcb(VcMaxRef=90.)),)
        return canopy(leaf_tree(:a, 1:8, medlyn; overrides),
            leaf_tree(:b, 9:12, constant), leaf_tree(:c, 13:16, tuzet))
    end
    cpu = run!(mixed_scene())
    mixed = run!(mixed_scene(); executor=PSE.GPU(), performance=true)
    @test PSE.Advanced.runtime_performance(mixed).counts[:scheduled_gpu_batches] == 3
    @test final_state(mixed, 10).Gₛ ≈ 0.15f0
    @test final_state(mixed, 4).A != final_state(mixed, 8).A
    for i in 1:16, name in keys(PSE.outputs_(Monteith()))
        @test isapprox(getproperty(final_state(mixed, i), name),
            getproperty(final_state(cpu, i), name); atol=3e-4, rtol=2e-4)
    end
    compare_scene(medlyn; n=4, photo=FvcbIter(), device=false)

    @testset "Weather varies by leaf and step in the same batch" begin
        reference = run!(spatial_scene(medlyn); steps=0)
        actual = run!(spatial_scene(medlyn); steps=0, executor=PSE.GPU(), performance=true)
        for (step, cells) in enumerate(CELLS)
            continue!(reference; steps=1)
            continue!(actual; steps=1)
            @test PSE.Advanced.runtime_performance(actual).counts[:scheduled_gpu_batches] == step
            check_leaf_outputs(reference, actual, 1:2)
            @test (final_state(actual, 1).Tₗ == final_state(actual, 2).Tₗ) == (cells[1] == cells[2])
        end
    end

    @testset "Tuzet reads current leaf dimensions, sky fraction and water potential" begin
        a, b = leaf_scene(tuzet; n=4), leaf_scene(tuzet; n=4)
        reference = run!(a)
        actual = run!(b; executor=PSE.GPU(), performance=true)
        initial = final_state(actual, 3).A
        for (model, sim) in ((a, reference), (b, actual))
            state = model_status(model, 3)
            state.d = 0.052
            state.sky_fraction = 0.35
            state.Ψₗ = -1.43
            continue!(sim)
        end
        @test PSE.Advanced.runtime_performance(actual).counts[:scheduled_gpu_batches] == 2
        @test final_state(actual, 3).A != initial
        check_leaf_outputs(reference, actual, 1:4)
    end

    @testset "Reused buffers follow the current objects and inputs" begin
        a, b = leaf_scene(medlyn; n=4), leaf_scene(medlyn; n=4)
        reference = run!(a)
        actual = run!(b; executor=PSE.GPU(), performance=true)
        for (model, sim) in ((a, reference), (b, actual))
            model_status(model, 2).aPPFD = 1000.
            model_status(model, 2).Ra_SW_f = 450.
            continue!(sim)
        end
        @test final_state(actual, 2).A ≈ final_state(reference, 2).A rtol=2e-4
        for (model, sim) in ((a, reference), (b, actual))
            remove_object!(model, 1)
            register_object!(model, Object(5; scale=:Leaf, parent=:tree,
                status=Status(aPPFD=500., Ra_SW_f=225., d=0.04, sky_fraction=0.5, Ψₗ=-1.)))
            continue!(sim)
        end
        @test PSE.Advanced.runtime_performance(actual).counts[:scheduled_gpu_batches] == 3
        for i in 2:5, name in keys(PSE.outputs_(Monteith()))
            @test isapprox(getproperty(final_state(reference, i), name),
                getproperty(final_state(actual, i), name); rtol=2e-4, atol=3e-4)
        end
    end

    # A heap-allocated trial status on Metal exhausted its device pool after
    # several launches. Reuse the same simulation for many more work items.
    @testset "Repeated work items keep their state private" begin
        n, steps = 2048, 64
        reference = run!(leaf_scene(medlyn; n); steps)
        sim = run!(leaf_scene(medlyn; n); executor=PSE.GPU(), performance=true)
        continue!(sim; steps=steps - 1)
        @test PSE.Advanced.runtime_performance(sim).counts[:scheduled_gpu_batches] == steps
        for name in keys(PSE.outputs_(Monteith()))
            @test all(1:n) do i
                isapprox(getproperty(final_state(reference, i), name),
                    getproperty(final_state(sim, i), name); atol=3e-4, rtol=2e-4)
            end
        end
    end
end

end
