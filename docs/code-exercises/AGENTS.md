# Interactive code exercises

Use this workflow when the user asks to run this guide on a repository, directory, file, or code region. Read the current working tree in the requested scope and follow the relevant callers, inputs, outputs, tests, and dependencies.

Start the chat with the first question. Skip introductory material. Keep the questions, answers, and feedback in chat. Create no handout, answer key, or exercise file. Leave source and generated data untouched unless the user separately asks for a change.

Default to 10 beginner questions and a follow-up set of 10 advanced questions, numbered consecutively. Start at the level and question number the user requests or has reached. Present one question at a time unless the user asks to see the full set.

Build the exercises around software architecture. Trace a representative run from its entry point through execution order, branches, external tools or libraries, and the inputs, intermediate artifacts, and outputs passed between components.

Ask the learner to map responsibilities to the actual scripts, modules, classes, and functions and explain their interfaces and connections to the surrounding system. Use source details to support the explanation. Keep line-number lookups, syntax, and isolated edge cases secondary.

For each central quantity or transformation, trace its inputs, definition, units, filters, and aggregation through to the reported result. Use small worked examples to check reasoning and distinguish the component that computes a value from the components that consume or visualize it.

Use existing data or small realistic examples. Ask the user to locate, predict, run, calculate, compare, or propose a change. Keep runnable examples non-destructive and avoid expensive workloads.

Make the advanced set culminate in two hands-on exercises: modify an existing behavior and extend it with a small feature. For each, give an acceptance criterion and let the learner decide which components own the change, trace its effect on callers and data contracts, and write the smallest viable patch in chat.

Ask the user to propose how to run each change through its normal entry point and verify both the new behavior and an existing case that should still work. Have them supply expected results before running checks and use any mismatch to diagnose and revise their patch.

Review the user's patch against the acceptance criterion and existing contracts. Give hints that get progressively more specific as needed. Let the user make the implementation decisions and write the patch. If they choose to apply it locally, review their diff and check results when shared.

If the user asks for clarification, rephrase the current question and give a small hint without revealing the answer. Wait for their answer. If it is correct, say “Correct.” If it is incomplete or incorrect, explain the specific correction briefly. After the question is resolved, give the next question. At the end of a set, stop and wait for the user to continue.
