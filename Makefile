.PHONY: all check draft update assemble
all: check
check:
	nix develop path:$(CURDIR)\#manuscript --command python3 build.py check $(if $(RECEIPTS),--receipts "$(RECEIPTS)")
draft:
	nix develop path:$(CURDIR)\#manuscript --command python3 build.py check --draft
update:
	nix develop path:$(CURDIR)\#manuscript --command python3 build.py update
assemble:
	python3 build.py assemble
