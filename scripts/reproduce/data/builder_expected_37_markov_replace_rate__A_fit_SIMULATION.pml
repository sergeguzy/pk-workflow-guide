test(){
	# drawn in the Model builder of the PK workflow app
	# compartments: Aa (amount), A1 (volume V), S0 (amount), S1 (amount), S2 (amount)
	# flows:
	#   Aa -> A1 : first-order rate
	#   A1 -> elimination : clearance
	#   S0 -> S1 : first-order rate
	#   S0 -> S2 : first-order rate
	#   S1 -> S0 : first-order rate
	#   S1 -> S2 : first-order rate
	# responses: CObs = C, STATE = continuous-time Markov process
	# SIMULATION version of the model (Markov: the states are drawn, not read from the data)
	C = A1 / V
	kS0S1 = kS0S1_0 * (1 + EmaxS0S1 * C / (EC50S0S1 + C))                  # replaces the structural parameter kS0S1
	deriv(Aa = - Ka * Aa)
	deriv(A1 = Ka * Aa - Cl * C)
	deriv(S0 = - kS0S1 * S0 - kS0S2 * S0 + kS1S0 * S1)
	deriv(S1 = kS0S1 * S0 - kS1S0 * S1 - kS1S2 * S1)
	deriv(S2 = kS0S2 * S0 + kS1S2 * S1)
	sequence {
		S0 = 1                  # initial value
		S1 = 0                  # initial value
		S2 = 0                  # initial value
	}
	dosepoint(Aa)
	error(CEps = 0.1)                    # additive SD
	observe(CObs = C + CEps * sqrt(1 + C^2 * (CMultStdev/sigma())^2))    # additive + proportional error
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
	stparm(V = tvV * exp(nV))
	stparm(Ka = tvKa * exp(nKa))
	stparm(Cl = tvCl * exp(nCl))
	stparm(kS0S2 = tvkS0S2)
	stparm(kS1S0 = tvkS1S0)
	stparm(kS1S2 = tvkS1S2)
	stparm(kS0S1_0 = tvkS0S1_0 * exp(nkS0S1_0))
	stparm(EmaxS0S1 = tvEmaxS0S1)
	stparm(EC50S0S1 = tvEC50S0S1)
	stparm(CMultStdev = tvCMultStdev)
	fixef(tvV = c(0, 10, ))
	fixef(tvKa = c(0, 1, ))
	fixef(tvCl = c(0, 1, ))
	fixef(tvkS0S2 = c(0, 0.00275, ))
	fixef(tvkS1S0 = c(0, 0.155, ))
	fixef(tvkS1S2 = c(0, 0.0017, ))
	fixef(tvkS0S1_0 = c(0, 0.0803, ))
	fixef(tvEmaxS0S1 = c(0, 1, ))
	fixef(tvEC50S0S1 = c(0, 2.2, ))
	fixef(tvCMultStdev = c(, 0.3, ))           # proportional SD of CObs
	ranef(diag(nV, nKa, nCl, nkS0S1_0) = c(0.1, 0.1, 0.1, 0.1))
}
