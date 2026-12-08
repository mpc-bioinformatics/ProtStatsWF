
test_that("Valid value plot default", {
  vvplot <- ValidValuePlot(D_long,
                           valueColumn = "intensity_norm",
                           groupColumn = "Group",
                           groupColours = NULL,
                           baseSize = 15)

  expect_snapshot(vvplot$table)
  vdiffr::expect_doppelganger("ValidValuePlot_test_file_1", vvplot$plot)
})

test_that("ValidValuePlot works without grouping", {
  vvplot <- ValidValuePlot(D_long,
                           valueColumn = "intensity_norm",
                           groupColumn = NULL,
                           groupColours = NULL,
                           baseSize = 15)

  expect_snapshot(vvplot$table)
  vdiffr::expect_doppelganger("ValidValuePlot_test_file_2", vvplot$plot)
})



## TODO: test different colours and base_size
