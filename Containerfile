# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
#
# Assumes chempas image has been built locally. See README instructions.
FROM chempas

COPY . quacs-toy-config

WORKDIR /mpas
