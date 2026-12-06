FC = gfortran
FFLAGS = -std=f2008 -O2 -Wall -Wextra -Wimplicit-interface -fcheck=all -ffpe-trap=invalid,zero,overflow
BUILD = build
.PHONY: all test example clean
all: $(BUILD)/libtribocharging.a
$(BUILD):
	mkdir -p $@
$(BUILD)/tribocharging.o: src/tribocharging.f90 | $(BUILD)
	$(FC) $(FFLAGS) -J$(BUILD) -I$(BUILD) -c $< -o $@
$(BUILD)/libtribocharging.a: $(BUILD)/tribocharging.o
	$(AR) rcs $@ $<
$(BUILD)/test_tribocharging: test/test_tribocharging.f90 $(BUILD)/libtribocharging.a
	$(FC) $(FFLAGS) -I$(BUILD) $^ -o $@
$(BUILD)/bipolar: example/bipolar.f90 $(BUILD)/libtribocharging.a
	$(FC) $(FFLAGS) -I$(BUILD) $^ -o $@
$(BUILD)/donor_acceptor: example/donor_acceptor.f90 $(BUILD)/libtribocharging.a
	$(FC) $(FFLAGS) -I$(BUILD) $^ -o $@
$(BUILD)/models: example/models.f90 $(BUILD)/libtribocharging.a
	$(FC) $(FFLAGS) -I$(BUILD) $^ -o $@
test: $(BUILD)/test_tribocharging
	./$(BUILD)/test_tribocharging
example: $(BUILD)/bipolar $(BUILD)/donor_acceptor $(BUILD)/models
	./$(BUILD)/bipolar
	./$(BUILD)/donor_acceptor
	./$(BUILD)/models
clean:
	rm -rf $(BUILD)
