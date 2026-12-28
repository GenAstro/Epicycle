# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

using AstroSolve
using AstroModels
using Documenter

DocMeta.setdocmeta!(AstroSolve, :DocTestSetup, :(using AstroSolve); recursive=true)
DocMeta.setdocmeta!(AstroModels, :DocTestSetup, :(using AstroModels); recursive=true)

makedocs(;
    # AstroModels defines the measurement and observation types the tracking-data page documents.
    modules=[AstroSolve, AstroModels],
    authors="Steve Hughes <steven.hughes@genastro.org>",
    sitename="AstroSolve.jl",
    format=Documenter.HTML(;
        canonical="https://GenAstro.github.io/Epicycle/AstroSolve/",
        edit_link="main",
        # Mermaid draws the diagrams written as <pre class="mermaid"> blocks.
        assets=[asset("https://cdn.jsdelivr.net/npm/mermaid@10.9.1/dist/mermaid.min.js"; class = :js, islocal = false)],
        # The API page holds every exported docstring, about 200 KiB, at Documenter's default limit.
        size_threshold_warn=300 * 1024,
        size_threshold=400 * 1024,
    ),
    pages=[
        "AstroSolve.jl" => "index.md",
        "Concepts"      => "concepts.md",
        "Parameter optimization" => "optimization.md",
        "Optimal control"        => "optimal_control.md",
        "Estimation"             => ["Overview"      => "estimation_overview.md",
                                     "Estimation"    => "estimation.md",
                                     "Measurements"  => "measurements.md",
                                     "Tracking data" => "estimation_tracking_data.md"],
        "API reference"          => "api.md",
    ],
    warnonly=Symbol[],     # a broken reference or a failing doctest fails the build
    # Not :exports: the site documents only the AstroModels names the tracking-data page uses.
    checkdocs=:none
)

deploydocs(;
    repo="github.com/GenAstro/Epicycle",
    target="build",
    dirname="AstroSolve",
    devbranch="main",
    push_preview=true,
    deploy_config=Documenter.GitHubActions()  # Uses GITHUB_TOKEN
)
