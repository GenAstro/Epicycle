# Copyright (C) 2025 Gen Astro LLC
# SPDX-License-Identifier: LicenseRef-GenAstro-SourceAvailable-1.0

using AstroModels
using Documenter

DocMeta.setdocmeta!(AstroModels, :DocTestSetup, :(using AstroModels); recursive=true)

makedocs(;
    modules=[AstroModels],
    authors="Steve Hughes <steven.hughes@genastro.org>",
    sitename="AstroModels.jl",
    format=Documenter.HTML(;
        canonical="https://GenAstro.github.io/Epicycle/AstroModels/",
        edit_link="main",
        assets=String[],
        sidebar_sitename=false,
        collapselevel=1,            # Spacecraft and Ground Station fold until opened
    ),
    pages=[
        "Quick Start" => "index.md",
        "Spacecraft" => [
            "Overview" => "spacecraft.md",
            "State" => "spacecraft_state.md",
            "Time" => "spacecraft_time.md",
            "Coordinate System" => "spacecraft_coord_sys.md",
            "Mass" => "spacecraft_mass.md",
            "Drag and SRP Geometry" => "spacecraft_geometry.md",
            "Transponders" => "spacecraft_transponders.md",
            "CAD Model" => "spacecraft_cad_model.md",
            "History" => "history.md",
        ],
        "Ground Station" => [
            "Overview" => "ground_station.md",
            "Displacement" => "ground_station_displacement.md",
            "Atmospheric Delay" => "ground_station_delay.md",
        ],
        "Solve-for Parameters" => "solve_for.md",
        "Reference" => "reference.md",
    ],
    warnonly=Symbol[],     # a broken reference, a failing doctest or an undocumented export fails the build
    checkdocs=:exports,
    linkcheck=false        # Skip external link checking
)

deploydocs(;
    repo="github.com/GenAstro/Epicycle",
    target="build",
    dirname="AstroModels",
    devbranch="main",
    push_preview=true,
    deploy_config=Documenter.GitHubActions()  # Uses GITHUB_TOKEN
)
