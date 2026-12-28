# Estimation Overview

How the parts of an orbit determination fit together. Each box is something you write or get back.

```@raw html
<pre class="mermaid">
%%{init: {"themeVariables": {"fontFamily": "Arial, sans-serif", "fontSize": "13px"}, "flowchart": {"useMaxWidth": true, "htmlLabels": true, "padding": 12}}}%%
flowchart LR
    subgraph Participants
        SC[Spacecraft]
        GS[GroundStation]
        KN[Known relay]
    end

    subgraph Tracking data
        FILE[Tracking file] --> OBS[Observations]
        FILE --> RAMP[Ramp table]
        RAMP -.-> OBS
    end

    subgraph Models
        PATH[SignalPath]
        MEAS[Measurement]
        NOISE[Noise model]
        PROP[Propagator]
        EV[Events]
    end

    SC --> PATH
    GS --> PATH
    KN --> PATH
    PATH --> MEAS
    NOISE --> MEAS

    SC --> PROB[ODProblem]
    PROP --> PROB
    EV --> PROB
    MEAS --> PROB
    VARY[Solve-for and consider] --> PROB

    subgraph Estimator
        EST[Batch, SRIF or EKF]
        EDIT[Editing criteria]
        CONV[Convergence]
        PN[Process noise]
    end

    PROB --> SOLVE((solve!))
    OBS --> SOLVE
    EST --> SOLVE
    EDIT --> EST
    CONV --> EST
    PN --> EST

    SOLVE --> FIT[Fit]
    FIT --> RES[Residuals]
    FIT --> STATE[Estimate and covariance]
</pre>
```

Participants go into signal paths, and a path with a noise model makes a measurement. The problem is the model: each spacecraft paired with its propagator, the events on its trajectory, the measurements, and what is solved for or considered. The observations are the data; they come from files with their ramp tables and meet the problem only in `solve!`. The estimator is the method, with its editing, convergence and process noise. `solve!` returns a fit, which holds the residuals and the estimate.
