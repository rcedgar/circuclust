# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Portability

New / edited code should be portable to Linux and Windows now, and to macOS later, ask if there is pragmatic motivation to be Linux-only.

## Testing

Run all tests under WSL, build portable Linux binary in bin/, ISA AVX2 (not later).

## Permissions

You (Claude) have permission to add, commit and push to the default branch. Do not commit without asking.

## Directories

Write plans to `claude_plans/DESCRIPTIVE_NAME.md`.

## Running processes

You may not use more than half the cores on this server unless prompted.
Before launching many processes or a process with many threads, check the current load
on the server and ask if the load is >50%.
