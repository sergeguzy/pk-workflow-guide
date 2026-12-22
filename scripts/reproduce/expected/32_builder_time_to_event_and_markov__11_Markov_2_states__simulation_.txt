test(){
	# drawn in the Model builder of the PK workflow app
	# compartments: S0 (amount), S1 (amount)
	# flows:
	#   S0 -> S1 : first-order rate
	#   S1 -> S0 : first-order rate
	# responses: STATE = continuous-time Markov process
	# SIMULATION version of the model (Markov: the states are drawn, not read from the data)
	deriv(S0 = - kS0S1 * S0 + kS1S0 * S1)
	deriv(S1 = kS0S1 * S0 - kS1S0 * S1)
	sequence {
		S0 = 0                  # initial value
		S1 = 1                  # initial value
	}
	# STATE: continuous-time MARKOV process - states S0 = 0, S1 = 1 (the compartments hold the state probabilities, sum = 1)
	#   each observation adds log P(observed state), then the compartments are reset to the observed state (1 in it, 0 elsewhere)
	#   SIMULATION version: the state is DRAWN from the probabilities (u = unif()) and the reset uses the drawn state
	real(u_STATE, s_STATE)
	LL(STATE, log((STATE == 0) * S0 + (STATE == 1) * S1),
	   simulate = {u_STATE = unif()
	               STATE = 1 * (u_STATE >= S0)
	               s_STATE = STATE},
	   doafter = {S0 = (s_STATE == 0); S1 = (s_STATE == 1)})
	stparm(kS0S1 = tvkS0S1)
	stparm(kS1S0 = tvkS1S0)
	fixef(tvkS0S1 = c(0, 1.12, ))
	fixef(tvkS1S0 = c(0, 0.582, ))
}
