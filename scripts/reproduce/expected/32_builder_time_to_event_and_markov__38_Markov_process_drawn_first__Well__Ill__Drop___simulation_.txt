test(){
	# drawn in the Model builder of the PK workflow app
	# compartments: Well (amount), Ill (amount), Drop (amount)
	# flows:
	#   Well -> Ill : first-order rate
	#   Well -> Drop : first-order rate
	#   Ill -> Well : first-order rate
	#   Ill -> Drop : first-order rate
	# responses: STATE = continuous-time Markov process
	# SIMULATION version of the model (Markov: the states are drawn, not read from the data)
	deriv(Well = - kWellIll * Well - kWellDrop * Well + kIllWell * Ill)
	deriv(Ill = kWellIll * Well - kIllWell * Ill - kIllDrop * Ill)
	deriv(Drop = kWellDrop * Well + kIllDrop * Ill)
	sequence {
		Well = 1                  # initial value
		Ill = 0                  # initial value
		Drop = 0                  # initial value
	}
	# STATE: continuous-time MARKOV process - states Well = 0, Ill = 1, Drop = 2 (the compartments hold the state probabilities, sum = 1)
	#   absorbing (no way back, e.g. dropout): Drop
	#   each observation adds log P(observed state), then the compartments are reset to the observed state (1 in it, 0 elsewhere)
	#   SIMULATION version: the state is DRAWN from the probabilities (u = unif()) and the reset uses the drawn state
	real(u_STATE, s_STATE)
	LL(STATE, log((STATE == 0) * Well + (STATE == 1) * Ill + (STATE == 2) * Drop),
	   simulate = {u_STATE = unif()
	               STATE = 1 * (u_STATE >= Well) * (u_STATE < (Well + Ill)) + 2 * (u_STATE >= (Well + Ill))
	               s_STATE = STATE},
	   doafter = {Well = (s_STATE == 0); Ill = (s_STATE == 1); Drop = (s_STATE == 2)})
	stparm(kWellIll = tvkWellIll)
	stparm(kWellDrop = tvkWellDrop)
	stparm(kIllWell = tvkIllWell)
	stparm(kIllDrop = tvkIllDrop)
	fixef(tvkWellIll = c(0, 0.211, ))
	fixef(tvkWellDrop = c(0, 0.0354, ))
	fixef(tvkIllWell = c(0, 0.0695, ))
	fixef(tvkIllDrop = c(0, 0.00626, ))
}
