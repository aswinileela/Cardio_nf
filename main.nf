#!/usr/bin/env nextflow
nextflow.enable.dsl = 2
include { SPEED_TEST } from './modules/speedtest'
workflow { SPEED_TEST() }
