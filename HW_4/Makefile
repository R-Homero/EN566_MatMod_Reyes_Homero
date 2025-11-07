.PHONY: ising clean-all all

#.------------------------------------ 
PART = 1
#.------------------------------------ 
all: ising
#.------------------------------------ 
ising: ising.py
	@echo "2D Ising Model Simulation"
	@echo "Part: $(PART)"
	@python ising.py --part "$(PART)"
#.------------------------------------
clean-all:
	@rm -f __pycache__ *.pdf *.png *.jpg *.jpeg
	@echo "All created files removed"