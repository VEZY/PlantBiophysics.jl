function check_repeated_steps(executor)
    # Short runs can pass even when each launch consumes more device memory.
    @testset "Repeated work items keep their state private" begin
        medlyn = Medlyn(0.03, 12.)
        n, steps = 2048, 64
        reference = run!(leaf_scene(medlyn; n); steps)
        sim = run!(leaf_scene(medlyn; n); executor, performance=true)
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
