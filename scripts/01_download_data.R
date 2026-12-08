# Download the modENCODE fly count data shipped with the rbioinfcookbook package.
url <- "https://raw.githubusercontent.com/danmaclean/rbioinfcookbook/HEAD/data/modencodefly.eset.rda"
dir.create("data", showWarnings = FALSE)
download.file(url, "data/modencodefly.eset.rda", mode = "wb")
