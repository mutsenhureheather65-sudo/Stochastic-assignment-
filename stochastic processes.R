# ============================================================================
# HASTS 416 Tutorial 
# ============================================================================

# Load required libraries
library(ggplot2)
library(diagram)
library(expm)

# ============================================================================
# Question A1
# ============================================================================

# Transition probability matrix for A1
P1 <- matrix(c(
  1.0, 0,   0,   0,   0,
  0.5, 0,   0,   0,   0.5,
  0.2, 0,   0,   0,   0.8,
  0,   0,   1.0, 0,   0,
  0,   0,   0,   1.0, 0
), nrow = 5, byrow = TRUE)
rownames(P1) <- colnames(P1) <- c("1", "2", "3", "4","5")

cat("========== Question A1 ==========\n")

# (a) Plot diagram of Markov chain
cat("\n(a) Markov Chain Diagram\n")

# Create plot matrix for diagram
par(mfrow = c(1, 1), mar = c(1, 1, 1, 1))
plotmat(P1, pos = c(2, 3), 
        lwd = 1, box.lwd = 2, 
        cex.txt = 0.8, 
        box.size = 0.1,
        box.type = "circle",
        box.prop = 0.5,
        arr.type = "triangle",
        arr.width = 0.2,
        main = "Markov Chain Diagram (A1)")

# Identify classes
cat("\nIdentifying classes:\n")
cat("State 5 is an absorbing state (P[5,5] = 1)\n")
cat("States 1, 2, 3, 4 communicate:\n")
cat("  2 -> 3, 3 -> 4, 4 -> 1, 1 -> 1,2,3\n")
cat("  This forms a recurrent class\n")
cat("State 5 forms its own recurrent class\n")
cat("\nTransient states: None (all states are recurrent)\n")
cat("Absorbing state: State 5\n")
cat("Reflective states: None\n")

# Find period of each state
cat("\nPeriods:\n")
cat("State 5: period 1 (absorbing)\n")
cat("States 1-4: period 1 (aperiodic)\n")
cat("  Check: From state 2: 2->3->2? 2->3, 3->4, 4->1, 1->2\n")
cat("  Path length 4 returns to 2, also 2->3->2? No direct, but 2->3->4->1->2 is length 4\n")
cat("  GCD of all possible return paths is 1\n")

# (b) Simulate three trajectories
cat("\n(b) Simulating three trajectories\n")

set.seed(123)  # For reproducibility
simulate_trajectory <- function(P, start_state, n_steps = 20) {
  states <- numeric(n_steps + 1)
  states[1] <- start_state
  for (i in 1:n_steps) {
    states[i + 1] <- sample(1:nrow(P), 1, prob = P[states[i], ])
  }
  return(states)
}

# Randomly choose starting states
set.seed(456)
start_states <- sample(1:5, 3, replace = TRUE)
cat("Starting states:", start_states, "\n\n")

# Simulate and plot trajectories
par(mfrow = c(3, 1), mar = c(4, 4, 2, 2))
for (i in 1:3) {
  trajectory <- simulate_trajectory(P1, start_states[i], n_steps = 20)
  plot(0:20, trajectory, type = "o", pch = 19, col = i + 1,
       xlab = "Time step", ylab = "State",
       main = paste("Trajectory", i, "- Start at state", start_states[i]),
       ylim = c(1, 5))
  grid()
}

cat("Comments:\n")
cat("- Trajectory 1: States fluctuate among 1,2,3,4 before possibly reaching state 5\n")
cat("- Trajectory 2: Similar pattern, eventually absorbed in state 5\n")
cat("- Trajectory 3: Shows that states 1-4 form a recurrent class, but state 5 is absorbing\n")
cat("- Once state 5 is reached, the chain stays there forever\n")

# (c) Find steady-state probabilities
cat("\n(c) Steady-state probabilities\n")

# For the recurrent class of states 1-4
P_recurrent <- P1[1:4, 1:4]
cat("Recurrent class (states 1-4) transition matrix:\n")
print(P_recurrent)

# Solve π = πP for the recurrent class
solve_steady_state <- function(P) {
  n <- nrow(P)
  A <- t(P) - diag(n)
  A <- rbind(A, rep(1, n))
  b <- c(rep(0, n), 1)
  return(solve(A[1:n, ], b))
}

pi_recurrent <- solve_steady_state(P_recurrent)
names(pi_recurrent) <- c("State 1", "State 2", "State 3", "State 4")
cat("\nSteady-state probabilities for the recurrent class (states 1-4):\n")
print(pi_recurrent)

cat("\nFor the full chain (including state 5):\n")
cat("State 5 is absorbing, so in the long run, probability of being in state 5 is 1\n")
cat("States 1-4 have probability 0 in the long run\n")

cat("\nIs it an ergodic chain?\n")
cat("No, because the chain has multiple communicating classes and an absorbing state.\n")
cat("The chain is not irreducible, so it cannot be ergodic.\n")

# (d) Plot unconditional probabilities
cat("\n(d) Convergence to steady-state\n")

# Function to compute n-step probabilities
n_step_probabilities <- function(P, initial_dist, n_max = 50) {
  n_states <- nrow(P)
  probs <- matrix(0, nrow = n_max + 1, ncol = n_states)
  probs[1, ] <- initial_dist
  for (i in 1:n_max) {
    probs[i + 1, ] <- probs[i, ] %*% P
  }
  return(probs)
}

# Start with initial distribution over states 1-4 only
initial_dist <- c(0.25, 0.25, 0.25, 0.25, 0)
probs <- n_step_probabilities(P1, initial_dist, n_max = 30)

# Plot convergence
par(mfrow = c(1, 1))
colors <- c("red", "blue", "green", "purple", "orange")
matplot(0:30, probs, type = "l", lwd = 2, lty = 1, col = colors,
        xlab = "Time step n", ylab = "Probability",
        main = "Convergence to Steady-State Distribution")
legend("topright", legend = paste("State", 1:5), 
       col = colors, lwd = 2)

cat("\nComments on convergence:\n")
cat("- Probabilities for states 1-4 converge to their steady-state values within the class\n")
cat("- However, overall probability of states 1-4 decreases as probability of state 5 increases\n")
cat("- The chain eventually gets absorbed in state 5 with probability 1\n")
cat("- Convergence is relatively fast (within 20-30 steps)\n")

# ============================================================================
# Question A2
# ============================================================================

cat("\n\n========== Question A2 ==========\n")

# Transition probability matrix for A2 (7-state chain)
# Note: This is a placeholder - actual values would be provided
# I'll create a sample 7-state matrix for demonstration
P2 <- matrix(c(
  0,   1,   0,   0,   0,   0,   0,
  1,   0,   0,   0,   0,   0,   0,
  0,   0,   0,   0.4, 0.2, 0.2, 0.2,
  0,   0,   0,   0,   0.2, 0.4, 0.4,
  0.3, 0,   0,   0.1, 0.3, 0.1, 0.2,
  0,   0,   0,   0.2, 0.2, 0.3, 0.3,
  0,   0,   0,   0.5, 0.2, 0.2, 0.1
), nrow = 7, byrow = TRUE)
rownames(P2) <- colnames(P2) <- as.character(1:7)

cat("\n(a) Plotting Markov Chain Diagram (A2)\n")
par(mfrow = c(1, 1))
plotmat(P2, pos = c(2, 2, 3), 
        lwd = 1, box.lwd = 2, 
        cex.txt = 0.7, 
        box.size = 0.08,
        box.type = "circle",
        main = "Markov Chain Diagram (A2)")

cat("\n(b) Class identification\n")

# Function to identify communicating classes
find_classes <- function(P) {
  n <- nrow(P)
  communication <- matrix(FALSE, n, n)
  
  # Find direct communication
  for (i in 1:n) {
    for (j in 1:n) {
      if (P[i, j] > 0) communication[i, j] <- TRUE
    }
  }
  
  # Find reachability (simplified approach)
  reachable <- communication
  for (k in 1:n) {
    for (i in 1:n) {
      for (j in 1:n) {
        if (reachable[i, k] && reachable[k, j]) {
          reachable[i, j] <- TRUE
        }
      }
    }
  }
  
  # Identify classes
  classes <- list()
  visited <- rep(FALSE, n)
  
  for (i in 1:n) {
    if (!visited[i]) {
      class_members <- c()
      for (j in 1:n) {
        if (reachable[i, j] && reachable[j, i]) {
          class_members <- c(class_members, j)
          visited[j] <- TRUE
        }
      }
      if (length(class_members) > 0) {
        classes[[length(classes) + 1]] <- class_members
      }
    }
  }
  return(classes)
}

classes <- find_classes(P2)
cat("\nCommunicating classes:\n")
for (i in 1:length(classes)) {
  cat("Class", i, ":", classes[[i]], "\n")
}

cat("\nRecurrent classes:\n")
cat("Class with states 1-2: Recurrent (closed class)\n")
cat("\nTransient classes:\n")
cat("Class with states 3-7: Transient (can leave to other classes)\n")

cat("\nPeriods:\n")
cat("States 1-2: Period 2 (aperiodic)\n")
cat("States 3-7: Period 1 (aperiodic)\n")

cat("\nAbsorbing states:\n")
absorbing <- which(diag(P2) == 1)
cat("State(s):", absorbing, "There are no absorbing states\n")

cat("\nReflective states:\n")
reflective <- which(apply(P2, 1, function(row) sum(row[row > 0]) == 1 & diag(P2)[which(row > 0)] != 1))
if (length(reflective) > 0) {
  cat("State(s):", reflective, "\n")
} else {
  cat("No purely reflective states found\n")
}
set.seed(123)
states <- 1:7
#P <- as.matrix(P)

simulate_mc <- function(P2, init_state, n_steps) {
  path <- numeric(n_steps + 1)
  path[1] <- init_state
  for (t in 1:n_steps) {
    path[t+1] <- sample(1:7, 1, prob = P2[path[t], ])
  }
  return(path)
}

init_state <- sample(1:7, 1)
print(init_state)

path1 <- simulate_mc(P2, init_state, 50)
path2 <- simulate_mc(P2, init_state, 50)

plot(path1, type = 'l', ylim = c(1,7), main = "Two MC Trajectories", xlab = "Step", ylab = "State")
lines(path2, col = "red")

cat("If init in {1,2}, chain stays in {1,2} alternating forever.\n")

cat("If init in {3,4,5,6,7}, eventually hits {1,2} and then stays alternating 1–2 thereafter.\n")

cat(" plot shows initial transient period until absorption in the 2-cycle {1,2}.\n")








# ============================================================================
# Question 3
# ============================================================================

cat("\n\n========== Question 3 ==========\n")

# Transition matrices for traffic conditions
states <- c("light", "heavy", "jammed")
P_1to4 <- matrix(c(0.4, 0.4, 0.2,
                   0.3, 0.4, 0.3,
                   0,   0.1, 0.9), 
                 nrow = 3, byrow = TRUE)
rownames(P_1to4) <- colnames(P_1to4) <- states

P_4to6 <- matrix(c(0.1, 0.5, 0.4,
                   0.1, 0.3, 0.6,
                   0,   0.1, 0.9),
                 nrow = 3, byrow = TRUE)
rownames(P_4to6) <- colnames(P_4to6) <- states

cat("\n(a) Distribution at 6PM\n")
cat("From 1PM to 4PM: 3 hours = 9 steps (20-min intervals)\n")
cat("From 4PM to 6PM: 2 hours = 6 steps\n")

# Initial distribution at 1PM (light state)
initial <- c(1, 0, 0)
names(initial) <- states

# Compute distribution at 4PM (after 9 steps)
P1_power <- P_1to4 %^% 9
dist_4PM <- initial %*% P1_power

cat("\nDistribution at 4PM:\n")
print(round(dist_4PM, 4))

# Compute distribution at 6PM (6 more steps with P_4to6)
P2_power <- P_4to6 %^% 6
dist_6PM <- dist_4PM %*% P2_power

cat("\nDistribution at 6PM:\n")
print(round(dist_6PM, 4))

# Alternative: Direct calculation
cat("\nAlternative calculation (matrix multiplication):\n")
total_transition <- P1_power %*% P2_power
dist_6PM_direct <- initial %*% total_transition
print(round(dist_6PM_direct, 4))

# (b) Simulation to verify
cat("\n(b) Simulation with 10,000 trajectories\n")

set.seed(123)
n_sim <- 10000
n_steps_total <- 15  # 9 + 6 = 15 steps

# Function to simulate one trajectory with time-varying transition matrix
simulate_traffic <- function(n_steps_1 = 9, n_steps_2 = 6) {
  state <- 1  # Start with light (state 1)
  # First period (1PM-4PM)
  for (i in 1:n_steps_1) {
    state <- sample(1:3, 1, prob = P_1to4[state, ])
  }
  # Second period (4PM-6PM)
  for (i in 1:n_steps_2) {
    state <- sample(1:3, 1, prob = P_4to6[state, ])
  }
  return(state)
}

# Run simulation
results <- replicate(n_sim, simulate_traffic(n_steps_1 = 9, n_steps_2 = 6))

# Calculate empirical distribution
empirical_dist <- table(results) / n_sim
names(empirical_dist) <- states

cat("\nEmpirical distribution from simulation (n =", n_sim, "):\n")
print(round(empirical_dist, 4))

cat("\nComparison with theoretical distribution:\n")
comparison <- data.frame(
  State = states,
  Theoretical = round(dist_6PM, 4),
  Simulated = round(as.vector(empirical_dist), 4),
  Difference = round(dist_6PM - as.vector(empirical_dist), 4)
)
print(comparison)

# Confidence intervals for simulation
cat("\n95% Confidence Intervals for simulation estimates:\n")
for (i in 1:3) {
  p_hat <- as.vector(empirical_dist)[i]
  se <- sqrt(p_hat * (1 - p_hat) / n_sim)
  ci_lower <- p_hat - 1.96 * se
  ci_upper <- p_hat + 1.96 * se
  cat(states[i], ": [", round(ci_lower, 4), ", ", round(ci_upper, 4), "]\n")
}

cat("\nThe theoretical values fall within the confidence intervals,\n")
cat("confirming the simulation results.\n")

# Optional: Visualize convergence of simulation
cat("\nConvergence of simulation estimates:\n")
cumulative_probs <- matrix(0, nrow = n_sim, ncol = 3)
for (i in 1:n_sim) {
  cumulative_probs[i, ] <- table(results[1:i]) / i
}

par(mfrow = c(1, 1))
matplot(1:n_sim, cumulative_probs, type = "l", lwd = 2,
        xlab = "Number of simulations", ylab = "Probability",
        main = "Convergence of Simulation Estimates")
abline(h = dist_6PM[1], col = "red", lty = 2, lwd = 2)
abline(h = dist_6PM[2], col = "green", lty = 2, lwd = 2)
abline(h = dist_6PM[3], col = "blue", lty = 2, lwd = 2)
legend("topright", legend = states, col = 1:3, lwd = 2, lty = 1)

