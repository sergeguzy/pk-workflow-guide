test(){
	# drawn in the Model builder of the PK workflow app
	# compartments: S0 (amount), S1 (amount), S2 (amount)
	# flows:
	#   S0 -> S1 : rate = kS0S1 * (1 + EmaxS0S1 * DOSE / (EC50S0S1 + DOSE)) * S0
	#   S0 -> S2 : first-order rate
	#   S1 -> S0 : first-order rate
	#   S1 -> S2 : first-order rate
	# responses: STATE = continuous-time Markov process
	# SIMULATION version of the model (Markov: the states are drawn, not read from the data)
	deriv(S0 = - (kS0S1 * (1 + EmaxS0S1 * DOSE / (EC50S0S1 + DOSE)) * S0) - kS0S2 * S0 + kS1S0 * S1)
	deriv(S1 = (kS0S1 * (1 + EmaxS0S1 * DOSE / (EC50S0S1 + DOSE)) * S0) - kS1S0 * S1 - kS1S2 * S1)
	deriv(S2 = kS0S2 * S0 + kS1S2 * S1)
	sequence {
		S0 = 1                  # initial value
		S1 = 0                  # initial value
		S2 = 0                  # initial value
	}
	covariate(DOSE)
	# STATE: continuous-time MARKOV process - states S0 = 0, S1 = 1, S2 = 2 (the compartments hold the state probabilities, sum = 1)
	#   absorbing (no way back, e.g. dropout): S2
	#   each observation adds log P(observed state), then the compartments are reset to the observed state (1 in it, 0 elsewhere)
	#   SIMULATION version: the state is DRAWN from the probabilities (u = unif()) and the reset uses the drawn state
	real(u_STATE, s_STATE)
	LL(STATE, log((STATE == 0) * S0 + (STATE == 1) * S1 + (STATE == 2) * S2),
	   simulate = {u_STATE = unif()
	               STATE = 1 * (u_STATE >= S0) * (u_STATE < (S0 + S1)) + 2 * (u_STATE >= (S0 + S1))
	               s_STATE = STATE},
	   doafter = {S0 = (s_STATE == 0); S1 = (s_STATE == 1); S2 = (s_STATE == 2)})
	stparm(kS0S2 = tvkS0S2)
	stparm(kS1S0 = tvkS1S0)
	stparm(kS1S2 = tvkS1S2)
	stparm(kS0S1 = tvkS0S1 * exp(nkS0S1))
	stparm(EmaxS0S1 = tvEmaxS0S1)
	stparm(EC50S0S1 = tvEC50S0S1)
	fixef(tvkS0S2 = c(0, 0.02, ))
	fixef(tvkS1S0 = c(0, 0.1, ))
	fixef(tvkS1S2 = c(0, 0.005, ))
	fixef(tvkS0S1 = c(0, 0.05, ))
	fixef(tvEmaxS0S1 = c(0, 4, ))
	fixef(tvEC50S0S1 = c(0, 50, ))
	ranef(diag(nkS0S1) = c(0.3))
}
