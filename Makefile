#? Phony targets 
.PHONY: plot
.PHONY: write
.PHONY: read
.PHONY: all
#.------------------------------------ 
#? Flags
FXN = "sin"
TXT = "data_file.txt"
FDT = "file_out.txt"
FMT = "pdf"
#.------------------------------------ 
all: 
	@echo "Input arguments"
	@echo "Function(s):    $(FXN)"
	@echo "Read from file: $(TXT)"
	@echo "Write to file:  $(FDT)"
	@echo "Plot format:    $(FMT)"
	@echo "----------------------"
	@python homework_1_test.py \
	--read_from_file $(TXT) \
	--print $(FMT) \
	--function $(FXN) 
#.------------------------------------ 
plot: homework_1_test.py
	@echo "Input arguments"
	@echo "Function(s):    $(FXN)"
	@echo "Read from file: $(TXT)"
	@echo "Plot format:    $(FMT)"
	@echo "----------------------"
	@python homework_1_test.py \
	--read_from_file $(TXT) \
	--print $(FMT) \
	--function $(FXN) 
#.------------------------------------ 
read: homework_1_test.py
	@echo "Read from file: $(TXT)"
	@echo "Plot format:    $(FMT)"
	@echo "----------------------"
	@python homework_1_test.py \
	--read_from_file $(TXT) \
	--print $(FMT)
#.------------------------------------ 
write: homework_1_test.py
	@echo "Function(s):    $(FXN)"
	@echo "Read from file: $(TXT)"
	@echo "Write to file:  $(FDT)"
	@echo "----------------------"
	@python homework_1_test.py \
	--read_from_file $(TXT) \
	--function $(FXN) \
	--write $(FDT) \
#.------------------------------------ 
clean-all:
	@rm -f __pycache__ $(FDT) *.pdf *.png *.jpg *.jpeg
	@echo "All created files removed"
clean-write:
	@rm -f $(FDT)
	@echo "Written file removed"
clean-plot:
	@rm -f *.pdf *.png *.jpg *.jpeg
	@echo "Plot(s) removed"