# Suppress default PDF graphics device during tests to prevent Rplots.pdf
pdf(NULL)
withr::defer(dev.off(), teardown_env())
