.PHONY: carbon golf

#.------------------------------------ 
WIDTH = 100
THETA = 45
#.------------------------------------ 
all: carbon golf
#.------------------------------------ 
golf: golf.py
	@echo "Golf ball trajectory"
	@python golf.py --plot "$(THETA)"
#.------------------------------------ 
carbon: carbon.py
	@echo "Radioactive decay of C-14"
	@echo "Time-step(s): $(WIDTH) (years) \n"
	@echo "----------------------"
	@echo "----------------------"
	@echo  "\n"
	@python carbon.py \
	--plot "$(WIDTH)"
#.------------------------------------ 
clean-all:
	@rm -f __pycache__ $(FDT) *.pdf *.png *.jpg *.jpeg
	@echo "All created files removed"