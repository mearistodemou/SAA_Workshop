## ============================================================
## Interactive bivariate continuous-time VAR simulator
##
## Latent dynamic model:
##
##   d eta(t) = [A eta(t) + b] dt + G dW(t)
##
## where:
##   A       = continuous-time drift matrix
##   b       = continuous intercept vector
##   Q = GG' = diffusion covariance matrix
##
## Observation model:
##
##   y(t) = eta(t) + measurement error
## ============================================================


## ------------------------------------------------------------
## Packages
## ------------------------------------------------------------

library(shiny)
library(ggplot2)
library(dplyr)
library(tidyr)
library(expm)

# Do not use library(MASS).
# MASS::mvrnorm() is called explicitly below, which prevents
# MASS::select() from masking dplyr::select().


## ------------------------------------------------------------
## Simulate a bivariate continuous-time process
## ------------------------------------------------------------

simulate_bivariate_ct <- function(
    n_subjects,
    times,
    drift,
    drift_sd,
    cint,
    cint_sd,
    diffusion_cov,
    t0_mean,
    t0_sd,
    measurement_sd,
    steps_per_time_unit = 100,
    seed = 1234
) {
  
  set.seed(seed)
  
  times <- as.numeric(times)
  n_obs <- length(times)
  
  if (n_obs < 2) {
    stop("At least two observation times are required.")
  }
  
  if (any(diff(times) <= 0)) {
    stop("Observation times must be strictly increasing.")
  }
  
  if (!all(dim(drift) == c(2, 2))) {
    stop("'drift' must be a 2 x 2 matrix.")
  }
  
  if (!all(dim(drift_sd) == c(2, 2))) {
    stop("'drift_sd' must be a 2 x 2 matrix.")
  }
  
  if (any(drift_sd < 0)) {
    stop("All values in 'drift_sd' must be non-negative.")
  }
  
  if (!all(dim(diffusion_cov) == c(2, 2))) {
    stop("'diffusion_cov' must be a 2 x 2 matrix.")
  }
  
  if (length(cint) != 2) {
    stop("'cint' must have length 2.")
  }
  
  if (length(cint_sd) != 2) {
    stop("'cint_sd' must have length 2.")
  }
  
  if (any(cint_sd < 0)) {
    stop("All values in 'cint_sd' must be non-negative.")
  }
  
  if (length(t0_mean) != 2) {
    stop("'t0_mean' must have length 2.")
  }
  
  if (length(t0_sd) != 2) {
    stop("'t0_sd' must have length 2.")
  }
  
  if (length(measurement_sd) != 2) {
    stop("'measurement_sd' must have length 2.")
  }
  
  subject_data <- vector(
    mode = "list",
    length = n_subjects
  )
  
  for (subi in seq_len(n_subjects)) {
    
    ## Subject-specific random effects
    ##
    ## Each parameter receives an independent normal deviation
    ## around its population mean.
    
    subject_drift <- drift + matrix(
      rnorm(
        n = 4,
        mean = 0,
        sd = as.vector(t(drift_sd))
      ),
      nrow = 2,
      byrow = TRUE
    )
    
    subject_cint <- rnorm(
      n = 2,
      mean = cint,
      sd = cint_sd
    )
    
    latent_states <- matrix(
      NA_real_,
      nrow = n_obs,
      ncol = 2
    )
    
    colnames(latent_states) <- c(
      "Latent1",
      "Latent2"
    )
    
    ## Subject-specific initial states
    
    latent_states[1, ] <- c(
      rnorm(
        n = 1,
        mean = t0_mean[1],
        sd = t0_sd[1]
      ),
      rnorm(
        n = 1,
        mean = t0_mean[2],
        sd = t0_sd[2]
      )
    )
    
    ## Move through the observation intervals
    
    for (obsi in 2:n_obs) {
      
      interval <- times[obsi] - times[obsi - 1]
      
      n_steps <- max(
        1L,
        ceiling(interval * steps_per_time_unit)
      )
      
      dt <- interval / n_steps
      
      current_state <- latent_states[obsi - 1, ]
      
      ## Euler-Maruyama updates within the interval
      
      for (stepi in seq_len(n_steps)) {
        
        # Deterministic instantaneous rate of change
        deterministic_change <- as.numeric(
          subject_drift %*% current_state + subject_cint
        )
        
        # Correlated stochastic change over interval dt
        if (all(abs(diffusion_cov) < sqrt(.Machine$double.eps))) {
          system_noise <- c(0, 0)
        } else {
          system_noise <- as.numeric(
            MASS::mvrnorm(
              n = 1,
              mu = c(0, 0),
              Sigma = diffusion_cov * dt
            )
          )
        }
        
        # Euler-Maruyama update
        current_state <- current_state +
          deterministic_change * dt +
          system_noise
      }
      
      latent_states[obsi, ] <- current_state
    }
    
    subject_data[[subi]] <- data.frame(
      Subject = subi,
      Time = times,
      Latent1 = latent_states[, 1],
      Latent2 = latent_states[, 2],
      Cint1 = subject_cint[1],
      Cint2 = subject_cint[2],
      Drift11 = subject_drift[1, 1],
      Drift12 = subject_drift[1, 2],
      Drift21 = subject_drift[2, 1],
      Drift22 = subject_drift[2, 2]
    )
  }
  
  data <- dplyr::bind_rows(subject_data)
  
  ## Add measurement error at the observation occasions
  
  data$Observed1 <- data$Latent1 +
    rnorm(
      n = nrow(data),
      mean = 0,
      sd = measurement_sd[1]
    )
  
  data$Observed2 <- data$Latent2 +
    rnorm(
      n = nrow(data),
      mean = 0,
      sd = measurement_sd[2]
    )
  
  return(data)
}


## ------------------------------------------------------------
## Exact deterministic expected trajectory
##
## The augmented-matrix solution also works when the drift
## matrix is singular, as in the linear-growth model.
## ------------------------------------------------------------

expected_ct_trajectory <- function(
    times,
    drift,
    cint,
    initial_state
) {
  
  augmented_matrix <- rbind(
    cbind(drift, cint),
    c(0, 0, 0)
  )
  
  expected_states <- t(
    vapply(
      times,
      FUN = function(time) {
        
        transition <- expm::expm(
          augmented_matrix * time
        )
        
        augmented_state <- transition %*%
          c(initial_state, 1)
        
        as.numeric(
          augmented_state[1:2]
        )
      },
      FUN.VALUE = numeric(2)
    )
  )
  
  data.frame(
    Time = times,
    Process1 = expected_states[, 1],
    Process2 = expected_states[, 2]
  )
}


## ------------------------------------------------------------
## User interface
## ------------------------------------------------------------

ui <- fluidPage(
  
  titlePanel(
    "What world does this dynamic model imply?"
  ),
  
  sidebarLayout(
    
    sidebarPanel(
      
      width = 4,
      
      selectInput(
        inputId = "preset",
        label = "Model preset",
        choices = c(
          "Linear growth",
          "Independent self-regulation",
          "Coupled processes",
          "Coupled processes with shared shocks",
          "Custom"
        ),
        selected = "Coupled processes with shared shocks"
      ),
      
      helpText(
        paste(
          "Choose a starting model or adjust the parameters manually.",
          "Click Simulate model after making changes."
        )
      ),
      
      hr(),
      
      h4("Drift matrix"),
      
      helpText(
        paste(
          "Rows indicate which process is changing.",
          "Columns indicate which process produces the effect."
        )
      ),
      
      fluidRow(
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "auto1",
            label = "Process 1 → Process 1",
            min = -1,
            max = 0.3,
            value = -0.40,
            step = 0.01
          )
        ),
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "cross12",
            label = "Process 2 → Process 1",
            min = -0.5,
            max = 0.5,
            value = 0.20,
            step = 0.01
          )
        )
      ),
      
      fluidRow(
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "cross21",
            label = "Process 1 → Process 2",
            min = -0.5,
            max = 0.5,
            value = 0,
            step = 0.01
          )
        ),
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "auto2",
            label = "Process 2 → Process 2",
            min = -1,
            max = 0.3,
            value = -0.30,
            step = 0.01
          )
        )
      ),
      
      checkboxInput(
        inputId = "vary_drift",
        label = "Allow between-subject variation in drift parameters",
        value = FALSE
      ),
      
      conditionalPanel(
        condition = "input.vary_drift === true",
        
        helpText(
          paste(
            "Each subject receives independent normal deviations",
            "around the population-mean drift parameters."
          )
        ),
        
        fluidRow(
          column(
            width = 6,
            sliderInput(
              inputId = "auto1_sd",
              label = "Between-subject SD: P1 → P1",
              min = 0,
              max = 0.40,
              value = 0.05,
              step = 0.01
            )
          ),
          column(
            width = 6,
            sliderInput(
              inputId = "cross12_sd",
              label = "Between-subject SD: P2 → P1",
              min = 0,
              max = 0.40,
              value = 0.05,
              step = 0.01
            )
          )
        ),
        
        fluidRow(
          column(
            width = 6,
            sliderInput(
              inputId = "cross21_sd",
              label = "Between-subject SD: P1 → P2",
              min = 0,
              max = 0.40,
              value = 0.05,
              step = 0.01
            )
          ),
          column(
            width = 6,
            sliderInput(
              inputId = "auto2_sd",
              label = "Between-subject SD: P2 → P2",
              min = 0,
              max = 0.40,
              value = 0.05,
              step = 0.01
            )
          )
        )
      ),
      
      hr(),
      
      h4("Continuous intercepts"),
      
      helpText(
        paste(
          "Continuous intercepts provide a constant push",
          "to the rate of change."
        )
      ),
      
      fluidRow(
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "cint1",
            label = "Intercept 1",
            min = -2,
            max = 4,
            value = 1,
            step = 0.1
          )
        ),
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "cint2",
            label = "Intercept 2",
            min = -2,
            max = 4,
            value = 1,
            step = 0.1
          )
        )
      ),
      
      checkboxInput(
        inputId = "vary_cint",
        label = "Allow between-subject variation in continuous intercepts",
        value = FALSE
      ),
      
      conditionalPanel(
        condition = "input.vary_cint === true",
        
        helpText(
          paste(
            "Each subject receives an independent normal deviation",
            "around the population-mean continuous intercept."
          )
        ),
        
        fluidRow(
          column(
            width = 6,
            sliderInput(
              inputId = "cint1_sd",
              label = "Between-subject SD: intercept 1",
              min = 0,
              max = 2,
              value = 0.30,
              step = 0.05
            )
          ),
          column(
            width = 6,
            sliderInput(
              inputId = "cint2_sd",
              label = "Between-subject SD: intercept 2",
              min = 0,
              max = 2,
              value = 0.30,
              step = 0.05
            )
          )
        )
      ),
      
      hr(),
      
      h4("Initial states"),
      
      fluidRow(
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "t01",
            label = "Mean initial state 1",
            min = -5,
            max = 15,
            value = 2,
            step = 0.1
          )
        ),
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "t02",
            label = "Mean initial state 2",
            min = -5,
            max = 15,
            value = 7,
            step = 0.1
          )
        )
      ),
      
      fluidRow(
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "t0sd1",
            label = "Initial-state SD 1",
            min = 0,
            max = 3,
            value = 0.75,
            step = 0.05
          )
        ),
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "t0sd2",
            label = "Initial-state SD 2",
            min = 0,
            max = 3,
            value = 0.75,
            step = 0.05
          )
        )
      ),
      
      hr(),
      
      h4("System noise"),
      
      fluidRow(
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "diff_sd1",
            label = "Diffusion SD 1",
            min = 0,
            max = 1,
            value = 0.30,
            step = 0.01
          )
        ),
        
        column(
          width = 6,
          
          sliderInput(
            inputId = "diff_sd2",
            label = "Diffusion SD 2",
            min = 0,
            max = 1,
            value = 0.30,
            step = 0.01
          )
        )
      ),
      
      sliderInput(
        inputId = "diff_cor",
        label = "Correlation between system shocks",
        min = -0.95,
        max = 0.95,
        value = 0.50,
        step = 0.05
      ),
      
      hr(),
      
      h4("Observation design"),
      
      sliderInput(
        inputId = "measurement_sd",
        label = "Measurement-error SD",
        min = 0,
        max = 2,
        value = 0.20,
        step = 0.05
      ),
      
      sliderInput(
        inputId = "n_subjects",
        label = "Number of subjects",
        min = 5,
        max = 100,
        value = 30,
        step = 5
      ),
      
      sliderInput(
        inputId = "n_show",
        label = "Number of subjects shown",
        min = 1,
        max = 30,
        value = 8,
        step = 1
      ),
      
      sliderInput(
        inputId = "n_obs",
        label = "Observations per subject",
        min = 5,
        max = 50,
        value = 21,
        step = 1
      ),
      
      sliderInput(
        inputId = "max_time",
        label = "Length of study",
        min = 2,
        max = 30,
        value = 20,
        step = 1
      ),
      
      numericInput(
        inputId = "seed",
        label = "Simulation seed",
        value = 1234,
        min = 1,
        step = 1
      ),
      
      hr(),
      
      checkboxInput(
        inputId = "show_expected",
        label = "Show deterministic model expectation",
        value = TRUE
      ),
      
      checkboxInput(
        inputId = "show_latent",
        label = "Show stochastic latent trajectories",
        value = TRUE
      ),
      
      checkboxInput(
        inputId = "show_observed",
        label = "Show observed measurements",
        value = FALSE
      ),
      
      checkboxInput(
        inputId = "show_mean",
        label = "Show simulated sample mean",
        value = TRUE
      ),
      
      actionButton(
        inputId = "simulate",
        label = "Simulate model",
        class = "btn-primary"
      )
    ),
    
    mainPanel(
      
      width = 8,
      
      uiOutput(
        outputId = "stability_message"
      ),
      
      plotOutput(
        outputId = "trajectory_plot",
        height = "520px"
      ),
      
      tabsetPanel(
        
        tabPanel(
          title = "Parameter interpretation",
          
          br(),
          
          verbatimTextOutput(
            outputId = "parameter_summary"
          )
        ),
        
        tabPanel(
          title = "Teaching questions",
          
          br(),
          
          tags$ol(
            
            tags$li(
              "Where do the two processes appear to be heading?"
            ),
            
            tags$li(
              "What changes when an auto-effect becomes more negative?"
            ),
            
            tags$li(
              "What does a positive cross-effect change?"
            ),
            
            tags$li(
              paste(
                "Can correlated system noise produce an association",
                "without a directional cross-effect?"
              )
            ),
            
            tags$li(
              paste(
                "Which patterns would you expect to see in residuals",
                "if one of these parameters were omitted?"
              )
            )
          )
        )
      )
    )
  )
)


## ------------------------------------------------------------
## Server
## ------------------------------------------------------------

server <- function(input, output, session) {
  
  
  ## ----------------------------------------------------------
  ## Preset models
  ## ----------------------------------------------------------
  
  observeEvent(input$preset, {
    
    if (input$preset != "Custom") {
      updateCheckboxInput(session, "vary_drift", value = FALSE)
      updateCheckboxInput(session, "vary_cint", value = FALSE)
    }
    
    if (input$preset == "Linear growth") {
      
      updateSliderInput(
        session,
        "auto1",
        value = 0
      )
      
      updateSliderInput(
        session,
        "auto2",
        value = 0
      )
      
      updateSliderInput(
        session,
        "cross12",
        value = 0
      )
      
      updateSliderInput(
        session,
        "cross21",
        value = 0
      )
      
      updateSliderInput(
        session,
        "cint1",
        value = 0.30
      )
      
      updateSliderInput(
        session,
        "cint2",
        value = 0.20
      )
      
      updateSliderInput(
        session,
        "diff_sd1",
        value = 0
      )
      
      updateSliderInput(
        session,
        "diff_sd2",
        value = 0
      )
      
      updateSliderInput(
        session,
        "diff_cor",
        value = 0
      )
      
    } else if (
      input$preset == "Independent self-regulation"
    ) {
      
      updateSliderInput(
        session,
        "auto1",
        value = -0.40
      )
      
      updateSliderInput(
        session,
        "auto2",
        value = -0.30
      )
      
      updateSliderInput(
        session,
        "cross12",
        value = 0
      )
      
      updateSliderInput(
        session,
        "cross21",
        value = 0
      )
      
      updateSliderInput(
        session,
        "cint1",
        value = 1
      )
      
      updateSliderInput(
        session,
        "cint2",
        value = 1
      )
      
      updateSliderInput(
        session,
        "diff_sd1",
        value = 0.30
      )
      
      updateSliderInput(
        session,
        "diff_sd2",
        value = 0.30
      )
      
      updateSliderInput(
        session,
        "diff_cor",
        value = 0
      )
      
    } else if (
      input$preset == "Coupled processes"
    ) {
      
      updateSliderInput(
        session,
        "auto1",
        value = -0.40
      )
      
      updateSliderInput(
        session,
        "auto2",
        value = -0.30
      )
      
      updateSliderInput(
        session,
        "cross12",
        value = 0.20
      )
      
      updateSliderInput(
        session,
        "cross21",
        value = 0
      )
      
      updateSliderInput(
        session,
        "cint1",
        value = 1
      )
      
      updateSliderInput(
        session,
        "cint2",
        value = 1
      )
      
      updateSliderInput(
        session,
        "diff_sd1",
        value = 0.30
      )
      
      updateSliderInput(
        session,
        "diff_sd2",
        value = 0.30
      )
      
      updateSliderInput(
        session,
        "diff_cor",
        value = 0
      )
      
    } else if (
      input$preset ==
      "Coupled processes with shared shocks"
    ) {
      
      updateSliderInput(
        session,
        "auto1",
        value = -0.40
      )
      
      updateSliderInput(
        session,
        "auto2",
        value = -0.30
      )
      
      updateSliderInput(
        session,
        "cross12",
        value = 0.20
      )
      
      updateSliderInput(
        session,
        "cross21",
        value = 0
      )
      
      updateSliderInput(
        session,
        "cint1",
        value = 1
      )
      
      updateSliderInput(
        session,
        "cint2",
        value = 1
      )
      
      updateSliderInput(
        session,
        "diff_sd1",
        value = 0.30
      )
      
      updateSliderInput(
        session,
        "diff_sd2",
        value = 0.30
      )
      
      updateSliderInput(
        session,
        "diff_cor",
        value = 0.50
      )
    }
  })
  
  
  ## ----------------------------------------------------------
  ## Collect parameter settings
  ## ----------------------------------------------------------
  
  parameters <- eventReactive(
    input$simulate,
    {
      
      drift <- matrix(
        c(
          input$auto1,
          input$cross12,
          input$cross21,
          input$auto2
        ),
        nrow = 2,
        byrow = TRUE
      )
      
      drift_sd <- if (isTRUE(input$vary_drift)) {
        matrix(
          c(
            input$auto1_sd,
            input$cross12_sd,
            input$cross21_sd,
            input$auto2_sd
          ),
          nrow = 2,
          byrow = TRUE
        )
      } else {
        matrix(0, nrow = 2, ncol = 2)
      }
      
      cint_sd <- if (isTRUE(input$vary_cint)) {
        c(input$cint1_sd, input$cint2_sd)
      } else {
        c(0, 0)
      }
      
      diffusion_covariance <- input$diff_cor *
        input$diff_sd1 *
        input$diff_sd2
      
      diffusion_cov <- matrix(
        c(
          input$diff_sd1^2,
          diffusion_covariance,
          diffusion_covariance,
          input$diff_sd2^2
        ),
        nrow = 2,
        byrow = TRUE
      )
      
      times <- seq(
        from = 0,
        to = input$max_time,
        length.out = input$n_obs
      )
      
      list(
        drift = drift,
        drift_sd = drift_sd,
        
        cint = c(
          input$cint1,
          input$cint2
        ),
        cint_sd = cint_sd,
        
        diffusion_cov = diffusion_cov,
        
        t0_mean = c(
          input$t01,
          input$t02
        ),
        
        t0_sd = c(
          input$t0sd1,
          input$t0sd2
        ),
        
        measurement_sd = rep(
          input$measurement_sd,
          2
        ),
        
        times = times,
        n_subjects = input$n_subjects,
        seed = input$seed
      )
    },
    ignoreNULL = FALSE
  )
  
  
  ## ----------------------------------------------------------
  ## Generate stochastic trajectories
  ## ----------------------------------------------------------
  
  simulated_data <- reactive({
    
    pars <- parameters()
    
    simulate_bivariate_ct(
      n_subjects = pars$n_subjects,
      times = pars$times,
      drift = pars$drift,
      drift_sd = pars$drift_sd,
      cint = pars$cint,
      cint_sd = pars$cint_sd,
      diffusion_cov = pars$diffusion_cov,
      t0_mean = pars$t0_mean,
      t0_sd = pars$t0_sd,
      measurement_sd = pars$measurement_sd,
      steps_per_time_unit = 100,
      seed = pars$seed
    )
  })
  
  
  ## ----------------------------------------------------------
  ## Deterministic model-implied expectation
  ## ----------------------------------------------------------
  
  expected_data <- reactive({
    
    pars <- parameters()
    
    expected_ct_trajectory(
      times = seq(
        from = min(pars$times),
        to = max(pars$times),
        length.out = 300
      ),
      drift = pars$drift,
      cint = pars$cint,
      initial_state = pars$t0_mean
    )
  })
  
  
  ## ----------------------------------------------------------
  ## Dynamic stability information
  ## ----------------------------------------------------------
  
  stability_information <- reactive({
    
    pars <- parameters()
    
    eigenvalues <- eigen(
      pars$drift
    )$values
    
    tolerance <- 1e-10
    
    is_zero_drift <- all(
      abs(pars$drift) < tolerance
    )
    
    stable <- all(
      Re(eigenvalues) < -tolerance
    )
    
    boundary <- !stable &&
      all(
        Re(eigenvalues) <= tolerance
      )
    
    fixed_point <- tryCatch(
      {
        as.numeric(
          -solve(
            pars$drift,
            pars$cint
          )
        )
      },
      error = function(e) {
        c(NA_real_, NA_real_)
      }
    )
    
    list(
      eigenvalues = eigenvalues,
      stable = stable,
      boundary = boundary,
      is_zero_drift = is_zero_drift,
      fixed_point = fixed_point
    )
  })
  
  
  ## ----------------------------------------------------------
  ## Realized subject-specific stability
  ## ----------------------------------------------------------
  
  subject_stability_information <- reactive({
    
    subject_parameters <- simulated_data() |>
      dplyr::distinct(
        Subject,
        Drift11,
        Drift12,
        Drift21,
        Drift22
      )
    
    max_real_eigenvalue <- vapply(
      seq_len(nrow(subject_parameters)),
      FUN = function(i) {
        subject_drift <- matrix(
          c(
            subject_parameters$Drift11[i],
            subject_parameters$Drift12[i],
            subject_parameters$Drift21[i],
            subject_parameters$Drift22[i]
          ),
          nrow = 2,
          byrow = TRUE
        )
        max(Re(eigen(subject_drift)$values))
      },
      FUN.VALUE = numeric(1)
    )
    
    tolerance <- 1e-10
    
    list(
      n_subjects = length(max_real_eigenvalue),
      n_stable = sum(max_real_eigenvalue < -tolerance),
      n_boundary = sum(abs(max_real_eigenvalue) <= tolerance),
      n_unstable = sum(max_real_eigenvalue > tolerance)
    )
  })
  
  
  ## ----------------------------------------------------------
  ## Stability message
  ## ----------------------------------------------------------
  
  output$stability_message <- renderUI({
    
    pars <- parameters()
    stability <- stability_information()
    subject_stability <- subject_stability_information()
    
    eigen_text <- paste(
      round(
        stability$eigenvalues,
        3
      ),
      collapse = ", "
    )
    
    random_drift_active <- any(pars$drift_sd > 0)
    
    subject_text <- if (random_drift_active) {
      paste0(
        " Realized subject-specific drift matrices: ",
        subject_stability$n_stable,
        " stable, ",
        subject_stability$n_boundary,
        " boundary, and ",
        subject_stability$n_unstable,
        " unstable out of ",
        subject_stability$n_subjects,
        "."
      )
    } else {
      ""
    }
    
    if (stability$is_zero_drift && !random_drift_active) {
      
      div(
        class = "alert alert-info",
        
        strong(
          "Linear-growth model. "
        ),
        
        paste0(
          "The drift matrix is zero, so its eigenvalues are ",
          eigen_text,
          ". The model has no self-regulation or unique fixed point. ",
          "With nonzero continuous intercepts, the expected ",
          "trajectories change linearly over time.",
          subject_text
        )
      )
      
    } else if (
      stability$stable &&
      subject_stability$n_unstable == 0
    ) {
      
      div(
        class = "alert alert-success",
        
        strong(
          "Stable dynamic system. "
        ),
        
        paste0(
          "All population-mean drift eigenvalues have negative real parts: ",
          eigen_text,
          ". The reference trajectory using the population-mean parameters ",
          "approaches an equilibrium.",
          subject_text
        )
      )
      
    } else if (stability$stable) {
      
      div(
        class = "alert alert-warning",
        
        strong(
          "Stable population mean, but unstable individual draws. "
        ),
        
        paste0(
          "The population-mean drift matrix is stable, with eigenvalues ",
          eigen_text,
          ", but the selected between-subject SDs generated at least one ",
          "unstable subject-specific drift matrix.",
          subject_text
        )
      )
      
    } else if (stability$boundary) {
      
      div(
        class = "alert alert-warning",
        
        strong(
          "Boundary-stable system. "
        ),
        
        paste0(
          "At least one drift eigenvalue has a real part close to zero: ",
          eigen_text,
          ". The population-mean process may not return to a unique equilibrium.",
          subject_text
        )
      )
      
    } else {
      
      div(
        class = "alert alert-danger",
        
        strong(
          "Unstable dynamic system. "
        ),
        
        paste0(
          "At least one drift eigenvalue has a positive real part: ",
          eigen_text,
          ". Some trajectories may move increasingly far ",
          "from equilibrium.",
          subject_text
        )
      )
    }
  })
  
  
  ## ----------------------------------------------------------
  ## Trajectory plot
  ## ----------------------------------------------------------
  
  output$trajectory_plot <- renderPlot({
    
    pars <- parameters()
    data <- simulated_data()
    
    n_show <- min(
      input$n_show,
      pars$n_subjects
    )
    
    selected_data <- data |>
      dplyr::filter(
        Subject <= n_show
      )
    
    latent_long <- selected_data |>
      dplyr::select(
        Subject,
        Time,
        Latent1,
        Latent2
      ) |>
      tidyr::pivot_longer(
        cols = c(
          Latent1,
          Latent2
        ),
        names_to = "Process",
        values_to = "Value"
      ) |>
      dplyr::mutate(
        Process = dplyr::recode(
          Process,
          Latent1 = "Process 1",
          Latent2 = "Process 2"
        )
      )
    
    observed_long <- selected_data |>
      dplyr::select(
        Subject,
        Time,
        Observed1,
        Observed2
      ) |>
      tidyr::pivot_longer(
        cols = c(
          Observed1,
          Observed2
        ),
        names_to = "Process",
        values_to = "Value"
      ) |>
      dplyr::mutate(
        Process = dplyr::recode(
          Process,
          Observed1 = "Process 1",
          Observed2 = "Process 2"
        )
      )
    
    expected_long <- expected_data() |>
      tidyr::pivot_longer(
        cols = c(
          Process1,
          Process2
        ),
        names_to = "Process",
        values_to = "Value"
      ) |>
      dplyr::mutate(
        Process = dplyr::recode(
          Process,
          Process1 = "Process 1",
          Process2 = "Process 2"
        )
      )
    
    sample_mean <- data |>
      dplyr::group_by(
        Time
      ) |>
      dplyr::summarise(
        Process1 = mean(Latent1),
        Process2 = mean(Latent2),
        .groups = "drop"
      ) |>
      tidyr::pivot_longer(
        cols = c(
          Process1,
          Process2
        ),
        names_to = "Process",
        values_to = "Value"
      ) |>
      dplyr::mutate(
        Process = dplyr::recode(
          Process,
          Process1 = "Process 1",
          Process2 = "Process 2"
        )
      )
    
    p <- ggplot()
    
    if (input$show_latent) {
      
      p <- p +
        geom_line(
          data = latent_long,
          aes(
            x = Time,
            y = Value,
            group = Subject
          ),
          alpha = 0.25,
          linewidth = 0.5
        )
    }
    
    if (input$show_observed) {
      
      p <- p +
        geom_point(
          data = observed_long,
          aes(
            x = Time,
            y = Value,
            group = Subject
          ),
          alpha = 0.35,
          size = 1
        )
    }
    
    if (input$show_mean) {
      
      p <- p +
        geom_line(
          data = sample_mean,
          aes(
            x = Time,
            y = Value
          ),
          linewidth = 1,
          linetype = "dashed"
        )
    }
    
    if (input$show_expected) {
      
      p <- p +
        geom_line(
          data = expected_long,
          aes(
            x = Time,
            y = Value
          ),
          linewidth = 1.3
        )
    }
    
    stability <- stability_information()
    
    if (
      stability$stable &&
      all(is.finite(stability$fixed_point))
    ) {
      
      equilibrium_data <- data.frame(
        Process = c(
          "Process 1",
          "Process 2"
        ),
        Equilibrium = stability$fixed_point
      )
      
      p <- p +
        geom_hline(
          data = equilibrium_data,
          aes(
            yintercept = Equilibrium
          ),
          linewidth = 0.6,
          linetype = "dotted"
        )
    }
    
    p +
      facet_wrap(
        ~ Process,
        ncol = 1,
        scales = "free_y"
      ) +
      labs(
        title = "Model-implied trajectories",
        subtitle = paste(
          "Thick solid line: reference using population-mean parameters;",
          "dashed line: simulated sample mean"
        ),
        x = "Time",
        y = "State"
      ) +
      theme_bw() +
      theme(
        legend.position = "none"
      )
  })
  
  
  ## ----------------------------------------------------------
  ## Parameter interpretation
  ## ----------------------------------------------------------
  
  output$parameter_summary <- renderPrint({
    
    pars <- parameters()
    stability <- stability_information()
    
    transition_1 <- expm::expm(
      pars$drift
    )
    
    cat(
      "CONTINUOUS-TIME DRIFT MATRIX\n\n"
    )
    
    print(
      round(
        pars$drift,
        3
      )
    )
    
    cat(
      "\nRows indicate the process changing.\n"
    )
    
    cat(
      "Columns indicate the process producing the effect.\n"
    )
    
    cat(
      "\nFor example:\n"
    )
    
    cat(
      "  drift[1, 2] = Process 2 effect on change in Process 1\n"
    )
    
    cat(
      "  drift[2, 1] = Process 1 effect on change in Process 2\n"
    )
    
    cat(
      "\n\nBETWEEN-SUBJECT SD OF DRIFT PARAMETERS\n\n"
    )
    
    print(
      round(
        pars$drift_sd,
        3
      )
    )
    
    cat(
      "\n\nCONTINUOUS INTERCEPT POPULATION MEANS\n\n"
    )
    
    print(
      round(
        pars$cint,
        3
      )
    )
    
    cat(
      "\n\nBETWEEN-SUBJECT SD OF CONTINUOUS INTERCEPTS\n\n"
    )
    
    print(
      round(
        pars$cint_sd,
        3
      )
    )
    
    realized_parameters <- simulated_data() |>
      dplyr::distinct(
        Subject,
        Cint1,
        Cint2,
        Drift11,
        Drift12,
        Drift21,
        Drift22
      )
    
    cat(
      "\n\nREALIZED SAMPLE SDS OF SUBJECT PARAMETERS\n\n"
    )
    
    print(
      round(
        vapply(
          realized_parameters[
            c(
              "Cint1",
              "Cint2",
              "Drift11",
              "Drift12",
              "Drift21",
              "Drift22"
            )
          ],
          stats::sd,
          FUN.VALUE = numeric(1)
        ),
        3
      )
    )
    
    cat(
      "\n\nDIFFUSION COVARIANCE MATRIX\n\n"
    )
    
    print(
      round(
        pars$diffusion_cov,
        3
      )
    )
    
    cat(
      "\n\nDRIFT EIGENVALUES\n\n"
    )
    
    print(
      round(
        stability$eigenvalues,
        3
      )
    )
    
    cat(
      "\n\nIMPLIED DISCRETE-TIME TRANSITION MATRIX FOR DELTA T = 1\n\n"
    )
    
    print(
      round(
        transition_1,
        3
      )
    )
    
    cat(
      "\n\nFIXED POINT\n\n"
    )
    
    if (
      stability$stable &&
      all(is.finite(stability$fixed_point))
    ) {
      
      names(stability$fixed_point) <- c(
        "Process 1",
        "Process 2"
      )
      
      print(
        round(
          stability$fixed_point,
          3
        )
      )
      
    } else if (
      stability$is_zero_drift &&
      !any(pars$drift_sd > 0)
    ) {
      
      cat(
        paste(
          "The zero-drift linear-growth model has no unique",
          "fixed point when the continuous intercepts are nonzero.\n"
        )
      )
      
    } else {
      
      cat(
        paste(
          "No stable unique fixed point is shown because the",
          "system is singular, boundary-stable, or unstable.\n"
        )
      )
    }
  })
}


## ------------------------------------------------------------
## Run app
## ------------------------------------------------------------

shinyApp(
  ui = ui,
  server = server
)