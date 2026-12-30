.PHONY: all check draft update assemble
all: check
check:
	bash ./with-toolchain.sh manuscript python3 build.py check $(if $(RECEIPTS),--receipts "$(RECEIPTS)")
draft:
	bash ./with-toolchain.sh manuscript python3 build.py check --draft
update:
	bash ./with-toolchain.sh manuscript python3 build.py update
assemble:
	python3 build.py assemble
