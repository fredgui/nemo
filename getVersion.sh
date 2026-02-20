#!/bin/bash
awk 'BEGIN{}/define MAIN_VERSION/{a=$3}/define MINOR_VERSION/{b=$3}/define REVISION/{c=$3}END{print a"."b"."c}' src/version.h
