MOOSE_DIR ?= /home/bm/opt/moose-coating/moose
FRAMEWORK_DIR := $(MOOSE_DIR)/framework
CXXFLAGS += -fopenmp
LDFLAGS += -fopenmp
include $(FRAMEWORK_DIR)/build.mk
include $(FRAMEWORK_DIR)/moose.mk
ALL_MODULES := no
PHASE_FIELD := yes
include $(MOOSE_DIR)/modules/modules.mk
APPLICATION_DIR := $(CURDIR)
APPLICATION_NAME := coating
BUILD_EXEC := yes
GEN_REVISION := no
include $(FRAMEWORK_DIR)/app.mk
