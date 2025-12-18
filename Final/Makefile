.PHONY: rossler clean-all all

#.------------------------------------ 
PART = 1
#.------------------------------------ 
all: rossler
#.------------------------------------ 
rossler: rossler_attractor.py
	@echo "Numerical solver for the Rössler attractor"
	@echo "Part: $(PART)"
	@python rossler_attractor.py --part "$(PART)"
#.------------------------------------
clean-all:
	@rm -f __pycache__ *.pdf *.png *.jpg *.jpeg
	@echo "All created files removed"