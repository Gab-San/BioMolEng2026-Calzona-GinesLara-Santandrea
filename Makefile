# Use the VS Code extension's Linux binary when codex is absent from PATH.
CODEX ?= $(or $(shell command -v codex),$(lastword $(wildcard $(HOME)/.vscode/extensions/openai.chatgpt-*/bin/linux-$(shell uname -m)/codex)),codex)

.PHONY: diagrams diagram-component diagram-sequence diagram-data-flow diagram-package

diagrams:
	"$(CODEX)" exec --sandbox workspace-write 'Read AGENTS.md. Refresh all four architecture diagrams from the current working tree. Diagram-only task: edit only the four documented Markdown files. Do not run make or invoke another agent.'

diagram-component:
	"$(CODEX)" exec --sandbox workspace-write 'Read AGENTS.md. Refresh only docs/architecture/components.md from the current working tree. Diagram-only task. Do not run make or invoke another agent.'

diagram-sequence:
	"$(CODEX)" exec --sandbox workspace-write 'Read AGENTS.md. Refresh only docs/architecture/sequence.md from the current working tree. Diagram-only task. Do not run make or invoke another agent.'

diagram-data-flow:
	"$(CODEX)" exec --sandbox workspace-write 'Read AGENTS.md. Refresh only docs/architecture/data-flow.md from the current working tree. Diagram-only task. Do not run make or invoke another agent.'

diagram-package:
	"$(CODEX)" exec --sandbox workspace-write 'Read AGENTS.md. Refresh only docs/architecture/packages.md from the current working tree. Diagram-only task. Do not run make or invoke another agent.'
