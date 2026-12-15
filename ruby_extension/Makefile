.DEFAULT_GOAL := all

RUBY ?= ruby
BUILD_DIR = .build
CONFIG = $(BUILD_DIR)/conf.mk

ifneq ($(filter-out clean distclean realclean,$(or $(MAKECMDGOALS),all)),)
include $(CONFIG)
endif

$(CONFIG): extconf.rb Makefile
	$(RUBY) extconf.rb

EXTENSION = ratlas.$(DLEXT)
SOURCES = rb_atlas.c $(wildcard blas/src/*/*.c lapack/src/*/*.c rotg/src/*/*.c)
OBJECTS = $(SOURCES:%.c=$(BUILD_DIR)/%.o)
INCLUDES = -Iblas/include -Ilapack/include -Irotg/include

.PHONY: all install install-so install-rb site-install site-install-so site-install-rb
.PHONY: clean distclean realclean
.DELETE_ON_ERROR:

all: $(EXTENSION)

$(EXTENSION): $(OBJECTS) Makefile
	$(ECHO) linking shared-object $@
	$(Q) $(LDSHARED) -o $@ $(OBJECTS) $(LIBPATH) $(DLDFLAGS) $(LIBS)
	$(Q) $(POSTLINK)

$(BUILD_DIR)/%.o: %.c $(CONFIG)
	$(ECHO) compiling $<
	$(Q) $(MAKEDIRS) $(@D)
	$(Q) $(CC) $(INCLUDES) $(INCFLAGS) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@

install site-install: install-so install-rb
site-install-so: install-so
site-install-rb: install-rb
install-rb:

install-so: $(EXTENSION)
	$(Q) $(MAKEDIRS) "$(sitearchdir)"
	$(INSTALL_PROG) $(EXTENSION) "$(sitearchdir)/$(EXTENSION)"

clean:
	rm -f ratlas.so
	rm -rf $(BUILD_DIR)/blas $(BUILD_DIR)/lapack $(BUILD_DIR)/rotg
	rm -f $(BUILD_DIR)/rb_atlas.o $(BUILD_DIR)/rb_atlas.d

distclean realclean: clean
	rm -f $(CONFIG) $(BUILD_DIR)/mkmf.log

-include $(OBJECTS:.o=.d)
