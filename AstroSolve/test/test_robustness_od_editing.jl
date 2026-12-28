# Copyright (C) 2026 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

# Editing settings outside the ranges GMAT allows for its equivalents are refused where they are
# given, with a message that names the setting and its range (spec Q3).

using AstroSolve
using AstroSolve: solve!
using Test

_ed_message(f) = try; f(); ""; catch e; e isa ArgumentError ? e.msg : "not an ArgumentError: $(typeof(e))"; end

@testset "editing robustness — SigmaEdit refuses values outside GMAT's ranges" begin
    for (kw, needle) in ((:initial, "initial must be greater than 0"), (:multiplier, "multiplier must be greater than 0"),
                         (:inner_multiplier, "inner_multiplier must be greater than 0"))
        for bad in (0.0, -1.0, NaN)
            @test occursin(needle, _ed_message(() -> SigmaEdit(; kw => bad)))
        end
    end
    @test occursin("additive must be a finite number", _ed_message(() -> SigmaEdit(additive = Inf)))
    @test occursin("freeze_after must be 0", _ed_message(() -> SigmaEdit(freeze_after = -1)))
    @test occursin("inner_iters must be at least 1", _ed_message(() -> SigmaEdit(inner_iters = 0)))
    @test SigmaEdit(additive = -0.5).additive == -0.5                   # any real number, as GMAT allows
    @test SigmaEdit(freeze_after = 0).freeze_after == 0
end

@testset "editing robustness — Batch's editing is an Editor, a SigmaEdit, a positive number or nothing" begin
    @test AstroSolve._editing(3.0) isa SigmaEdit
    @test AstroSolve._editing(Inf) === nothing
    @test occursin("multiplier must be greater than 0", _ed_message(() -> AstroSolve._editing(-3.0)))
    @test occursin("multiplier must be greater than 0", _ed_message(() -> AstroSolve._editing(NaN)))
    @test occursin("Batch's editing must be an Editor, a SigmaEdit", _ed_message(() -> AstroSolve._editing("3")))
    @test AstroSolve._editing(Editor(Reject(TwoWayRange); statistical = 4.0)).multiplier == 4.0
    @test AstroSolve._editing(Editor(Reject(TwoWayRange))) === nothing
end
