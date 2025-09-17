.PHONY: carbon golf

#.------------------------------------ 
WIDTH = 100
THETA = 45
#.------------------------------------ 
all: carbon golf
#.------------------------------------ 
golf: golf.py
	@echo "Golf ball trajectory"
	@echo "Angle: $(THETA) degrees"
	@echo "----------------------"
	@python golf.py --plot $(THETA)
#.------------------------------------ 
carbon: Carbon_decay.pdf
Carbon_decay.pdf: carbon.py
	@echo "Radioactive decay of C-14"
	@echo "Time-step: $(WIDTH) (years)"
	@echo "----------------------"
	@python carbon.py --plot $(WIDTH) 
#.------------------------------------ 
clean-all:
	@rm -f __pycache__ $(FDT) *.pdf *.png *.jpg *.jpeg
	@echo "All created files removed"