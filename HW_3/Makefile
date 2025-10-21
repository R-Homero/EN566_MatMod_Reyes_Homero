.PHONY: oscillator poisson rnumbers rwalk diffusion gases clean-all all

#.------------------------------------ 
PART = 1
#.------------------------------------ 
all: oscillator poisson rnumbers rwalk diffusion gases
#.------------------------------------ 
oscillator: oscillator.py
	@echo "Harmonic Oscillator Simulation"
	@echo "Part: $(PART)"
	@echo "if PART=1 (analytical question), oscillator.py changes to PART=2"
	@python oscillator.py --part "$(PART)"
#.------------------------------------
poisson: poisson.py
	@echo "Poisson Equation Solver"
	@echo "Part: $(PART)"
	@python poisson.py --part "$(PART)"
#.------------------------------------
rnumbers: rnumbers.py
	@echo "Random Number Generation"
	@echo "Part: $(PART)"
	@python rnumbers.py --part "$(PART)"
#.------------------------------------
rwalk: rwalk.py
	@echo "2D Random Walk Simulation"
	@echo "Part: $(PART)"
	@python rwalk.py --part "$(PART)"
#.------------------------------------
diffusion: diffusion.py
	@echo "Diffusion Simulation"
	@python diffusion.py
#.------------------------------------
gases: gases.py
	@echo "Mixing of two gases Simulation
	@python gases.py
#.------------------------------------
clean-all:
	@rm -f __pycache__ *.pdf *.png *.jpg *.jpeg
	@echo "All created files removed"