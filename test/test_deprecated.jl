using Test
using QuantumHamiltonian

@testset "deprecated" begin
    (hs, σ) = QuantumHamiltonian.Toolkit.spin_half_system(4)
    for (old, BT) in [(represent_array, SortedIndexedVector), (represent_dict, DictIndexedVector)]
        expected = represent(hs, UInt, BT)
        for hsr in [
            (@test_deprecated old(hs)),
            (@test_deprecated old(hs, UInt)),
            (@test_deprecated old(hs, expected.basis.elements)),
        ]
            @test hsr.basis isa BT
            @test hsr.basis.elements == expected.basis.elements
        end
    end
end
