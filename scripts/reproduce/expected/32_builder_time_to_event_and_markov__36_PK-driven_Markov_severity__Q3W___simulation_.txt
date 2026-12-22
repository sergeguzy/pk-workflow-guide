test(){
	# drawn in the Model builder of the PK workflow app
	# compartments: Aa (amount), A1 (volume V), S0 (amount), S1 (amount), S2 (amount)
	# flows:
	#   Aa -> A1 : first-order rate
	#   A1 -> elimination : clearance
	#   S0 -> S1 : rate = kS0S1 * (1 + SlopeS0S1 * C) * S0
	#   S1 -> S0 : first-order rate
	#   S1 -> S2 : rate = kS1S2 * (1 + SlopeS1S2 * C) * S1
	#   S2 -> S1 : rate = kS2S1 * exp(BetaS2S1 * C) * S2
	# responses: CObs = C, STATE = continuous-time Markov process
	# SIMULATION version of the model (Markov: the states are drawn, not read from the data)
	C = A1 / V
	deriv(Aa = - Ka * Aa)
	deriv(A1 = Ka * Aa - Cl * C)
	deriv(S0 = - (kS0S1 * (1 + SlopeS0S1 * C) * S0) + kS1S0 * S1)
	deriv(S1 = (kS0S1 * (1 + SlopeS0S1 * C) * S0) - kS1S0 * S1 - (kS1S2 * (1 + SlopeS1S2 * C) * S1) + (kS2S1 * exp(BetaS2S1 * C) * S2))
	deriv(S2 = (kS1S2 * (1 + SlopeS1S2 * C) * S1) - (kS2S1 * exp(BetaS2S1 * C) * S2))
	sequence {
		S0 = 1                  # initial value
		S1 = 0                  # initial value
		S2 = 0                  # initial value
	}
	dosepoint(Aa)
	error(CEps = 0.1)                    # additive SD
	observe(CObs = C + CEps * sqrt(1 + C^2 * (CMultStdev/sigma())^2))    # additive + proportional error
	# STATE: continuous-time MARKOV process - states S0 = 0, S1 = 1, S2 = 2 (the compartments hold the state probabilities, sum = 1)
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
	stparm(kS1S0 = tvkS1S0)
	stparm(kS0S1 = tvkS0S1 * exp(nkS0S1))
	stparm(SlopeS0S1 = tvSlopeS0S1)
	stparm(kS1S2 = tvkS1S2 * exp(nkS1S2))
	stparm(SlopeS1S2 = tvSlopeS1S2)
	stparm(kS2S1 = tvkS2S1)
	stparm(BetaS2S1 = tvBetaS2S1)
	stparm(CMultStdev = tvCMultStdev)
	fixef(tvV = c(0, 10, ))
	fixef(tvKa = c(0, 1, ))
	fixef(tvCl = c(0, 1, ))
	fixef(tvkS1S0 = c(0, 0.223, ))
	fixef(tvkS0S1 = c(0, 0.0587, ))
	fixef(tvSlopeS0S1 = c(, 0, ))
	fixef(tvkS1S2 = c(0, 0.072, ))
	fixef(tvSlopeS1S2 = c(, 0, ))
	fixef(tvkS2S1 = c(0, 0.117, ))
	fixef(tvBetaS2S1 = c(, 0, ))
	fixef(tvCMultStdev = c(, 0.3, ))           # proportional SD of CObs
	ranef(diag(nV, nKa, nCl, nkS0S1, nkS1S2) = c(0.1, 0.1, 0.1, 0.1, 0.1))
}
