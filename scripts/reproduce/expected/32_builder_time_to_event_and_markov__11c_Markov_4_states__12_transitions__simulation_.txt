test(){
	# drawn in the Model builder of the PK workflow app
	# compartments: S0 (amount), S1 (amount), S2 (amount), S3 (amount)
	# flows:
	#   S0 -> S1 : first-order rate
	#   S0 -> S2 : first-order rate
	#   S0 -> S3 : first-order rate
	#   S1 -> S0 : first-order rate
	#   S1 -> S2 : first-order rate
	#   S1 -> S3 : first-order rate
	#   S2 -> S0 : first-order rate
	#   S2 -> S1 : first-order rate
	#   S2 -> S3 : first-order rate
	#   S3 -> S0 : first-order rate
	#   S3 -> S1 : first-order rate
	#   S3 -> S2 : first-order rate
	# responses: STATE = continuous-time Markov process
	# SIMULATION version of the model (Markov: the states are drawn, not read from the data)
	deriv(S0 = - kS0S1 * S0 - kS0S2 * S0 - kS0S3 * S0 + kS1S0 * S1 + kS2S0 * S2 + kS3S0 * S3)
	deriv(S1 = kS0S1 * S0 - kS1S0 * S1 - kS1S2 * S1 - kS1S3 * S1 + kS2S1 * S2 + kS3S1 * S3)
	deriv(S2 = kS0S2 * S0 + kS1S2 * S1 - kS2S0 * S2 - kS2S1 * S2 - kS2S3 * S2 + kS3S2 * S3)
	deriv(S3 = kS0S3 * S0 + kS1S3 * S1 + kS2S3 * S2 - kS3S0 * S3 - kS3S1 * S3 - kS3S2 * S3)
	real(seen_STATE)                  # Markov: 0 before the first visit of the subject, 1 after it
	sequence {
		seen_STATE = 0                  # no visit yet
		S0 = (STATENow == 0)                  # initial value
		S1 = (STATENow == 1)                  # initial value
		S2 = (STATENow == 2)                  # initial value
		S3 = (STATENow == 3)                  # initial value
	}
	# STATE: continuous-time MARKOV process - states S0 = 0, S1 = 1, S2 = 2, S3 = 3 (the compartments hold the state probabilities, sum = 1)
	#   each observation adds log P(observed state), then the compartments are reset to the observed state (1 in it, 0 elsewhere)
	#   the first visit of a subject only sets its state (seen_STATE = 0 before it): the likelihood starts at the second visit
	#   SIMULATION version: the state is DRAWN from the probabilities (u = unif()) and the reset uses the drawn state
	covariate(STATENow)                  # the first observed state only (start of each subject); the later states are drawn
	real(u_STATE, s_STATE)
	LL(STATE, (seen_STATE == 1 ? log((STATE == 0) * S0 + (STATE == 1) * S1 + (STATE == 2) * S2 + (STATE == 3) * S3) : 0),
	   simulate = {u_STATE = unif()
	               STATE = (seen_STATE == 1 ? 1 * (u_STATE >= S0) * (u_STATE < (S0 + S1)) + 2 * (u_STATE >= (S0 + S1)) * (u_STATE < (S0 + S1 + S2)) + 3 * (u_STATE >= (S0 + S1 + S2)) : STATENow)
	               s_STATE = STATE},
	   doafter = {S0 = (s_STATE == 0); S1 = (s_STATE == 1); S2 = (s_STATE == 2); S3 = (s_STATE == 3); seen_STATE = 1})
	stparm(kS0S1 = tvkS0S1)
	stparm(kS0S2 = tvkS0S2)
	stparm(kS0S3 = tvkS0S3)
	stparm(kS1S0 = tvkS1S0)
	stparm(kS1S2 = tvkS1S2)
	stparm(kS1S3 = tvkS1S3)
	stparm(kS2S0 = tvkS2S0)
	stparm(kS2S1 = tvkS2S1)
	stparm(kS2S3 = tvkS2S3)
	stparm(kS3S0 = tvkS3S0)
	stparm(kS3S1 = tvkS3S1)
	stparm(kS3S2 = tvkS3S2)
	fixef(tvkS0S1 = c(0, 0.194, ))
	fixef(tvkS0S2 = c(0, 0.0337, ))
	fixef(tvkS0S3 = c(0, 0.000422, ))
	fixef(tvkS1S0 = c(0, 0.281, ))
	fixef(tvkS1S2 = c(0, 0.136, ))
	fixef(tvkS1S3 = c(0, 0.00139, ))
	fixef(tvkS2S0 = c(0, 0.0111, ))
	fixef(tvkS2S1 = c(0, 0.235, ))
	fixef(tvkS2S3 = c(0, 0.0848, ))
	fixef(tvkS3S0 = c(0, 0.01, ))
	fixef(tvkS3S1 = c(0, 0.0157, ))
	fixef(tvkS3S2 = c(0, 0.195, ))
}
