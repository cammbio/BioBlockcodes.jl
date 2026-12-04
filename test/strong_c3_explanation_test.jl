using BioSequences
using BioBlockcodes
using Test


@testset "is_1_circular" begin
    @testset "happy path" begin
        @test is_1_circular(LongDNA{4}.(["ACA", "TGT"])) == true
        @test is_1_circular(LongDNA{4}.(["ATC", "GGA", "CTT"])) == true
    end


    @testset "sad path" begin
        @test is_1_circular(LongDNA{4}.(["AAC", "ACA"])) == false
        @test is_1_circular(LongDNA{4}.(["ACG", "CGA"])) == false
    end


    @testset "invalid codon set" begin
        @test_throws ArgumentError is_1_circular(LongDNA{4}.(["AAA"]))
    end
end


@testset "get_edge_types" begin
    @testset "single codon" begin
        e1, e2 = get_edge_types(LongDNA{4}.(["ACG"]))
        @test e1 == Set([("A", "CG"), ("AC", "G")])
        @test e2 == Set([("C", "GA"), ("GA", "C")])
    end


    @testset "edges of the extended graph" begin
        codon_set = LongDNA{4}.(["ACA", "TGT", "AGA", "TCT"])
        e1, e2 = get_edge_types(codon_set)
        cgd = CodonGraphData(codon_set)
        _expand_graph!(cgd)
        @test union(e1, e2) == Set(cgd.edge_labels)
    end
end


@testset "get_shortest_forbidden_cycle" begin
    @testset "cycle of length 4" begin
        @test get_shortest_forbidden_cycle(LongDNA{4}.(["ACA", "TGT", "AGA", "TCT"])) ==
              ["C", "AA", "G", "TT"]
    end


    @testset "cycle of length 8" begin
        cycle = get_shortest_forbidden_cycle(LongDNA{4}.(["ACG", "CGT", "ATG", "CAT"]))
        @test cycle == ["A", "CG", "T", "GA", "C", "AT", "G", "TC"]
    end


    @testset "strong C3, no cycle" begin
        @test get_shortest_forbidden_cycle(LongDNA{4}.(["ATC", "GGA", "CTT"])) == String[]
    end


    @testset "agrees with is_strong_c3 for 1-circular codon sets" begin
        for codons in (["ATG", "ACG", "TTC", "TCC"], ["AAC", "AAG", "CTT", "GTT"], ["CTC", "GCC", "TCG"])
            codon_set = LongDNA{4}.(codons)
            @test is_1_circular(codon_set)
            @test isempty(get_shortest_forbidden_cycle(codon_set)) == is_strong_c3(codon_set)
        end
    end
end


@testset "get_minimal_obstruction" begin
    @testset "not strong C3" begin
        codon_set = LongDNA{4}.(["ATG", "ACG", "TTC", "TCC"])
        obstruction = get_minimal_obstruction(codon_set)
        @test obstruction == LongDNA{4}.(["TTC", "TCC"])
        @test !is_strong_c3(obstruction)
        @test all(is_strong_c3(filter(!=(codon), obstruction)) for codon in obstruction)
    end


    @testset "obstruction with five codons" begin
        codon_set = LongDNA{4}.(["CAC", "CGA", "CTC", "GGC", "TGG"])
        @test get_minimal_obstruction(codon_set) == codon_set
    end


    @testset "strong C3" begin
        @test isempty(get_minimal_obstruction(LongDNA{4}.(["ATC", "GGA", "CTT"])))
    end
end


@testset "get_property_witnesses" begin
    @testset "all properties hold except self-complementary" begin
        w = get_property_witnesses(LongDNA{4}.(["ATC", "GGA", "CTT"]))
        @test isempty(w.g_cycle) && w.comma_witness === nothing && w.shift_witness === nothing
        @test w.shifted_pair === nothing && isempty(w.forbidden_cycle) && isempty(w.minimal_obstruction)
        @test w.missing_anticodons == [("ATC", "GAT"), ("GGA", "TCC"), ("CTT", "AAG")]
    end


    @testset "not comma-free" begin
        w = get_property_witnesses(LongDNA{4}.(["ACA", "CAG"]))
        @test w.comma_witness == ("ACA", "CAG", "ACA", 3)
    end


    @testset "not C3, alpha_1 not circular" begin
        w = get_property_witnesses(LongDNA{4}.(["AAC", "CCA"]))
        @test isempty(w.g_cycle)
        @test w.shift_witness.shift == 1
        @test w.shift_witness.codon_set == ["ACA", "CAC"]
        @test w.shift_witness.cycle == ["A", "CA", "C", "AC"]
    end


    @testset "not circular and not 1-circular" begin
        w = get_property_witnesses(LongDNA{4}.(["AAC", "ACA"]))
        @test w.g_cycle == ["A", "AC"]
        @test w.shifted_pair == ("AAC", "ACA")
    end
end
