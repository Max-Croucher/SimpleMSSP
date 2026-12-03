# This file is part of Simple MSSP.
# Simple MSSP is free software: you can redistribute it and/or modify it under the
# terms of the GNU General Public License as published by the Free Software Foundation, version 3 of the License.

# Simple MSSP is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
# without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
# See the GNU General Public License for more details.

# You should have received a copy of the GNU General Public License along with Foobar. If not, see <https://www.gnu.org/licenses/>.

# makefile
# makefile for building the SimpleMSSP Python module and a CLI alternative
# Author: Max Croucher
# Email: mpccroucher@gmail.com
# September 2025


# Aliases for system commands. You may need to change these depending on your system's configuration
PYTHON=python3 # Command or path for Python 3.x
PIP=$(PYTHON) -m pip # Command or path for Python's Pip module
PYBUILD=$(PYTHON) -m build # Command or path for Python's Build module

CC=gcc # Command or path for a C compiler
CFLAGS=-O4 -Werror -Wall # Flags used for building the alternative CLI program

DEL=rm # Command or path for the operating system's delete program
MKDIR=mkdir

all: python CLI

###########################################################
# Python build commands

python: shortest-paths

shortest-paths: src/pathfinding.c src/heap.c setup.py
	$(PYBUILD)
	$(PIP) install dist/*.whl --force-reinstall

##########################################################
# CLI build commands


# to compile with optional features or modes, add preprocessor flags (see src/cli.c for details)
# to the following line:
CLIFLAGS=

CLI: mkbin bin/simple-mssp

mkbin:
	$(MKDIR) -p bin

bin/heap.o: src/heap.c src/heap.h
	$(CC) -c $(CFLAGS) $< -o $@ -lm $(CLIFLAGS)

bin/sssplib.o: src/sssplib.c src/heap.h src/sssplib.h
	$(CC) -c $(CFLAGS) $< -o $@ $(CLIFLAGS)

bin/mssp.o: src/cli.c src/heap.h src/sssplib.h
	$(CC) -c $(CFLAGS) $< -o $@ -lm $(CLIFLAGS)

bin/simple-mssp: bin/mssp.o bin/heap.o bin/sssplib.o
	$(CC) $(CFLAGS) $^ -o $@ -lm $(CLIFLAGS)

##########################################################
# Clean project to remove temporary files
.PHONY: clean
clean: 
	-$(DEL) bin/*.o
	-$(DEL) -r SimpleMSSP.egg-info